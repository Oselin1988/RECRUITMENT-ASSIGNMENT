#!/usr/bin/env python3
"""Deterministic seven-sample ONT-style simulation for the BioAI assignment.

Run from the VM after uploading this file to:
  /mnt/data/BioAI_ONT_Assignment/simulation/simulate_dataset.py

Required VM environment: Badread, samtools, Biopython.
No reference downloads are performed by this script.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import random
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

from Bio import SeqIO

# ---------------------------------------------------------------------
# Fixed, documented simulation settings
# ---------------------------------------------------------------------
SEED = 20261126

MIN_READ_LENGTH = 500
MAX_READ_LENGTH = 10_000
READ_LENGTH_MEAN = 3_500
READ_LENGTH_SD = 1_800

ERROR_MODEL = "nanopore2023"
QSCORE_MODEL = "nanopore2023"
# Badread identity distribution: mean, maximum, standard deviation.
# 92% is an intentionally degraded stress-test setting, not a claim
# about the typical quality of all R10.4.1 sequencing runs.
IDENTITY_MODEL = "92,99,3"

# Declared synthetic calibration only; NOT a physical conversion from
# plasma copies/mL to read coverage.
PATHOGEN_DEPTH_PER_COPY_PER_ML = 0.001

# Relative Badread depths, each measured against its own reference.
COMMENSAL_DEPTH_X = 0.05
CONTAMINANT_DEPTH_X = 0.005
HOST_PANEL_DEPTH_X = 1.0

# Computationally manageable host representation: 100 non-overlapping
# 250-kb regions sampled from GRCh38.p14 chromosomes 1-22 and X.
HOST_WINDOW_COUNT = 100
HOST_WINDOW_LENGTH = 250_000

PROJECT = Path(__file__).resolve().parents[1]
REFERENCE_DIR = PROJECT / "references"
BACTERIAL_DIR = REFERENCE_DIR / "bacteria"
HUMAN_REFERENCE = (
    REFERENCE_DIR
    / "human"
    / "Homo_sapiens_GRCh38.p14_primary_chromosomes.fna"
)

FASTQ_DIR = PROJECT / "fastq"
SIMULATION_DIR = PROJECT / "simulation"
GROUND_TRUTH_DIR = PROJECT / "ground_truth"
LOG_DIR = PROJECT / "logs"
TEMP_DIR = SIMULATION_DIR / "_badread_temp"

PATHOGENS = {
    "Klebsiella pneumoniae": {
        "accession": "NC_009648.1",
        "file": "Klebsiella_pneumoniae_MGH78578_NC_009648.1.fna",
    },
    "Pseudomonas aeruginosa": {
        "accession": "NC_002516.2",
        "file": "Pseudomonas_aeruginosa_PAO1_NC_002516.2.fna",
    },
    "Staphylococcus aureus": {
        "accession": "NC_007793.1",
        "file": "Staphylococcus_aureus_USA300_FPR3757_NC_007793.1.fna",
    },
}

COMMENSAL = {
    "organism": "Staphylococcus epidermidis",
    "accession": "NC_004461.1",
    "file": "Staphylococcus_epidermidis_ATCC12228_NC_004461.1.fna",
}

# All five AM1 replicons are documented in the reference manifest.
# For simulation, use only the chromosome. This avoids inventing plasmid
# copy-number ratios that were not measured or specified.
CONTAMINANT = {
    "organism": "Methylorubrum extorquens AM1",
    "simulation_accession": "NC_012808.1",
    "simulation_file": "Methylorubrum_extorquens_AM1_NC_012808.1.fna",
    "documented_replicons": [
        "NC_012807.1",
        "NC_012808.1",
        "NC_012809.1",
        "NC_012810.1",
        "NC_012811.1",
    ],
}

# GRCh38.p14 RefSeq chromosome accessions 1-22 and X. Y is excluded
# because donor sex was not specified.
HUMAN_CHROMOSOMES = [
    "NC_000001.11", "NC_000002.12", "NC_000003.12",
    "NC_000004.12", "NC_000005.10", "NC_000006.12",
    "NC_000007.14", "NC_000008.11", "NC_000009.12",
    "NC_000010.11", "NC_000011.10", "NC_000012.12",
    "NC_000013.11", "NC_000014.9", "NC_000015.10",
    "NC_000016.10", "NC_000017.11", "NC_000018.10",
    "NC_000019.10", "NC_000020.11", "NC_000021.9",
    "NC_000022.11", "NC_000023.11",
]

SAMPLES = [
    {
        "sample_id": "S01",
        "sample_type": "confirmed_infection",
        "pathogen": "Staphylococcus aureus",
        "copies_per_ml": 10,
        "hard_case": True,
        "difficult_case": False,
    },
    {
        "sample_id": "S02",
        "sample_type": "confirmed_infection",
        "pathogen": "Pseudomonas aeruginosa",
        "copies_per_ml": 1_000,
        "hard_case": False,
        "difficult_case": False,
    },
    {
        "sample_id": "S03",
        "sample_type": "confirmed_infection",
        "pathogen": "Klebsiella pneumoniae",
        "copies_per_ml": 10_000,
        "hard_case": False,
        "difficult_case": False,
    },
    {
        "sample_id": "S04",
        "sample_type": "healthy_donor",
        "pathogen": None,
        "copies_per_ml": 0,
        "hard_case": False,
        "difficult_case": False,
    },
    {
        "sample_id": "S05",
        "sample_type": "healthy_donor",
        "pathogen": None,
        "copies_per_ml": 0,
        "hard_case": False,
        "difficult_case": False,
    },
    {
        "sample_id": "S06",
        "sample_type": "healthy_donor",
        "pathogen": None,
        "copies_per_ml": 0,
        "hard_case": False,
        "difficult_case": False,
    },
    {
        "sample_id": "S07",
        "sample_type": "extraction_blank",
        "pathogen": None,
        "copies_per_ml": 0,
        "hard_case": False,
        "difficult_case": True,
    },
]


def run_checked(command: list[str], **kwargs: Any) -> subprocess.CompletedProcess:
    """Run a command and raise a readable error if it fails."""
    try:
        return subprocess.run(command, check=True, **kwargs)
    except FileNotFoundError as exc:
        raise RuntimeError(f"Required executable not found: {command[0]}") from exc
    except subprocess.CalledProcessError as exc:
        raise RuntimeError(
            f"Command failed (exit {exc.returncode}): {' '.join(command)}"
        ) from exc


def write_tsv(path: Path, rows: list[dict[str, Any]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fields,
            delimiter="\t",
            extrasaction="ignore",
        )
        writer.writeheader()
        writer.writerows(rows)


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def check_tools_and_references() -> None:
    for tool in ("badread", "samtools"):
        if shutil.which(tool) is None:
            raise RuntimeError(
                f"{tool} is not available on PATH. Activate the bioai_ont environment."
            )

    required = [
        HUMAN_REFERENCE,
        BACTERIAL_DIR / COMMENSAL["file"],
        BACTERIAL_DIR / CONTAMINANT["simulation_file"],
    ]
    required.extend(
        BACTERIAL_DIR / info["file"] for info in PATHOGENS.values()
    )

    missing = [str(path) for path in required if not path.is_file() or path.stat().st_size == 0]
    if missing:
        raise FileNotFoundError(
            "Required reference file(s) missing or empty:\n" + "\n".join(missing)
        )


def make_human_host_panel() -> Path:
    """Create a deterministic 25-Mb panel of non-overlapping GRCh38 windows."""
    fai_path = Path(str(HUMAN_REFERENCE) + ".fai")
    if not fai_path.exists():
        print("Indexing human reference with samtools faidx...")
        run_checked(["samtools", "faidx", str(HUMAN_REFERENCE)])

    lengths: dict[str, int] = {}
    with fai_path.open(encoding="utf-8") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            lengths[fields[0]] = int(fields[1])

    missing = [chrom for chrom in HUMAN_CHROMOSOMES if chrom not in lengths]
    if missing:
        raise RuntimeError(f"Expected human chromosomes missing from FAI: {missing}")

    rng = random.Random(SEED)
    occupied: dict[str, list[tuple[int, int]]] = {chrom: [] for chrom in HUMAN_CHROMOSOMES}
    selected: list[tuple[str, int, int]] = []
    weights = [lengths[chrom] for chrom in HUMAN_CHROMOSOMES]
    attempts = 0

    while len(selected) < HOST_WINDOW_COUNT:
        attempts += 1
        if attempts > 100_000:
            raise RuntimeError("Unable to select enough non-overlapping human windows.")

        chrom = rng.choices(HUMAN_CHROMOSOMES, weights=weights, k=1)[0]
        start = rng.randint(1, lengths[chrom] - HOST_WINDOW_LENGTH + 1)
        end = start + HOST_WINDOW_LENGTH - 1
        if any(start <= old_end and end >= old_start for old_start, old_end in occupied[chrom]):
            continue

        occupied[chrom].append((start, end))
        selected.append((chrom, start, end))

    order = {chrom: i for i, chrom in enumerate(HUMAN_CHROMOSOMES)}
    selected.sort(key=lambda item: (order[item[0]], item[1]))
    regions = [f"{chrom}:{start}-{end}" for chrom, start, end in selected]

    output = SIMULATION_DIR / "human_host_windows.fna"
    temporary = output.with_suffix(".fna.tmp")
    with temporary.open("w", encoding="utf-8") as handle:
        run_checked(
            ["samtools", "faidx", str(HUMAN_REFERENCE), *regions],
            stdout=handle,
        )
    temporary.replace(output)

    total_bases = 0
    sequence_count = 0
    for record in SeqIO.parse(str(output), "fasta"):
        total_bases += len(record.seq)
        sequence_count += 1

    expected_bases = HOST_WINDOW_COUNT * HOST_WINDOW_LENGTH
    if sequence_count != HOST_WINDOW_COUNT or total_bases != expected_bases:
        raise RuntimeError(
            f"Human panel validation failed: {sequence_count} windows, "
            f"{total_bases:,} bases; expected {HOST_WINDOW_COUNT} windows, "
            f"{expected_bases:,} bases."
        )

    manifest = SIMULATION_DIR / "human_window_manifest.tsv"
    write_tsv(
        manifest,
        [
            {"chromosome": chrom, "start": start, "end": end, "length": end - start + 1}
            for chrom, start, end in selected
        ],
        ["chromosome", "start", "end", "length"],
    )
    print(f"Human host panel: {sequence_count} non-overlapping windows, {total_bases:,} bp.")
    return output


def create_ground_truth() -> None:
    """Record baseline contents before the separate reagent-contamination step."""
    rows: list[dict[str, Any]] = []

    for sample in SAMPLES:
        sid = sample["sample_id"]
        sample_type = sample["sample_type"]

        # Explicit present/absent status for each of the three target pathogens.
        for organism, ref in PATHOGENS.items():
            present = sample["pathogen"] == organism
            copies = sample["copies_per_ml"] if present else 0
            rows.append({
                "sample_id": sid,
                "sample_type": sample_type,
                "organism": organism,
                "role": "target_pathogen",
                "present_before_contamination": int(present),
                "introduced_by_contamination": 0,
                "present_at_sequencing": int(present),
                "copies_per_ml": copies,
                "relative_depth_x": round(copies * PATHOGEN_DEPTH_PER_COPY_PER_ML, 6),
                "reference_accession": ref["accession"],
                "design_stage": "pre_reagent_contamination",
            })

        is_plasma = sample_type != "extraction_blank"
        rows.append({
            "sample_id": sid,
            "sample_type": sample_type,
            "organism": COMMENSAL["organism"],
            "role": "commensal_near_neighbour",
            "present_before_contamination": int(is_plasma),
            "introduced_by_contamination": 0,
            "present_at_sequencing": int(is_plasma),
            "copies_per_ml": "",
            "relative_depth_x": COMMENSAL_DEPTH_X if is_plasma else 0,
            "reference_accession": COMMENSAL["accession"],
            "design_stage": "pre_reagent_contamination",
        })
        rows.append({
            "sample_id": sid,
            "sample_type": sample_type,
            "organism": "Homo sapiens",
            "role": "host_background",
            "present_before_contamination": int(is_plasma),
            "introduced_by_contamination": 0,
            "present_at_sequencing": int(is_plasma),
            "copies_per_ml": "",
            "relative_depth_x": HOST_PANEL_DEPTH_X if is_plasma else 0,
            "reference_accession": "GCF_000001405.40",
            "design_stage": "pre_reagent_contamination",
        })

        # Stage-aware row for the deliberately introduced reagent contaminant.
        # It was absent from baseline composition but is present in the final
        # mixture that is sequenced. The companion contamination schedule gives
        # the same event and its simulated relative depth.
        rows.append({
            "sample_id": sid,
            "sample_type": sample_type,
            "organism": CONTAMINANT["organism"],
            "role": "simulated_reagent_contaminant",
            "present_before_contamination": 0,
            "introduced_by_contamination": 1,
            "present_at_sequencing": 1,
            "copies_per_ml": "",
            "relative_depth_x": CONTAMINANT_DEPTH_X,
            "reference_accession": CONTAMINANT["simulation_accession"],
            "design_stage": "post_baseline_pre_sequencing",
        })

    ground_fields = [
        "sample_id", "sample_type", "organism", "role",
        "present_before_contamination", "introduced_by_contamination",
        "present_at_sequencing", "copies_per_ml",
        "relative_depth_x", "reference_accession", "design_stage",
    ]
    write_tsv(SIMULATION_DIR / "ground_truth.tsv", rows, ground_fields)
    write_tsv(GROUND_TRUTH_DIR / "ground_truth.tsv", rows, ground_fields)

    # The contaminant is a separate post-baseline contamination event.
    contamination_rows = []
    for sample in SAMPLES:
        contamination_rows.append({
            "sample_id": sample["sample_id"],
            "organism": CONTAMINANT["organism"],
            "role": "simulated_reagent_contaminant",
            "introduced_after_baseline_design": 1,
            "relative_depth_x": CONTAMINANT_DEPTH_X,
            "simulation_reference_accession": CONTAMINANT["simulation_accession"],
            "documented_replicons": ";".join(CONTAMINANT["documented_replicons"]),
            "stage": "post_baseline_pre_sequencing",
        })

    contamination_fields = [
        "sample_id", "organism", "role", "introduced_after_baseline_design",
        "relative_depth_x", "simulation_reference_accession",
        "documented_replicons", "stage",
    ]
    write_tsv(
        SIMULATION_DIR / "contamination_schedule.tsv",
        contamination_rows,
        contamination_fields,
    )
    write_tsv(
        GROUND_TRUTH_DIR / "contamination_schedule.tsv",
        contamination_rows,
        contamination_fields,
    )

    metadata = []
    for sample in SAMPLES:
        metadata.append({
            "sample_id": sample["sample_id"],
            "sample_type": sample["sample_type"],
            "target_pathogen": sample["pathogen"] or "none",
            "pathogen_copies_per_ml": sample["copies_per_ml"],
            "deliberately_hard_case": int(sample["hard_case"]),
            "deliberately_difficult_case": int(sample["difficult_case"]),
            "low_load_challenge_candidate": int(sample["sample_id"] == "S01"),
        })
    write_tsv(
        SIMULATION_DIR / "sample_metadata.tsv",
        metadata,
        [
            "sample_id", "sample_type", "target_pathogen",
            "pathogen_copies_per_ml", "deliberately_hard_case",
            "deliberately_difficult_case", "low_load_challenge_candidate",
        ],
    )

    if len(rows) != 42 or len(contamination_rows) != 7:
        raise RuntimeError("Unexpected ground-truth or contamination schedule row count.")
    print(
        "Ground truth: 42 sample-organism records across 7 samples, "
        "including stage-labelled AM1 contamination rows."
    )
    print("Contamination schedule: 7 records (AM1 introduced into all 7 samples).")


def run_badread_component(
    sample_id: str,
    component: str,
    reference: Path,
    depth_x: float,
    seed: int,
    fastq_handle,
    next_read_number: int,
) -> tuple[dict[str, Any], int]:
    """Run Badread for one reference component and append length-filtered reads."""
    safe_component = re.sub(r"[^A-Za-z0-9_]+", "_", component)
    temporary_fastq = TEMP_DIR / f"{sample_id}_{safe_component}.fastq"
    log_file = LOG_DIR / f"badread_{sample_id}_{safe_component}.log"

    command = [
        "badread", "simulate",
        "--reference", str(reference),
        "--quantity", f"{depth_x:.6f}x",
        "--length", f"{READ_LENGTH_MEAN},{READ_LENGTH_SD}",
        "--identity", IDENTITY_MODEL,
        "--error_model", ERROR_MODEL,
        "--qscore_model", QSCORE_MODEL,
        "--seed", str(seed),
        "--junk_reads", "1",
        "--random_reads", "1",
        "--chimeras", "1",
    ]

    with temporary_fastq.open("w", encoding="utf-8") as out, log_file.open("w", encoding="utf-8") as log:
        run_checked(command, stdout=out, stderr=log)

    count = 0
    total_bases = 0
    lengths: list[int] = []
    for record in SeqIO.parse(str(temporary_fastq), "fastq"):
        length = len(record.seq)
        if not MIN_READ_LENGTH <= length <= MAX_READ_LENGTH:
            continue
        next_read_number += 1
        record.id = f"{sample_id}_read_{next_read_number:08d}"
        record.name = record.id
        record.description = record.id
        SeqIO.write(record, fastq_handle, "fastq")
        count += 1
        total_bases += length
        lengths.append(length)

    temporary_fastq.unlink(missing_ok=True)

    n50 = 0
    cumulative = 0
    for length in sorted(lengths, reverse=True):
        cumulative += length
        if cumulative >= total_bases / 2:
            n50 = length
            break

    result = {
        "sample_id": sample_id,
        "component": component,
        "reference_file": str(reference.relative_to(PROJECT)),
        "requested_depth_x": depth_x,
        "seed": seed,
        "reads_after_length_filter": count,
        "bases_after_length_filter": total_bases,
        "minimum_read_length_bp": min(lengths) if lengths else 0,
        "maximum_read_length_bp": max(lengths) if lengths else 0,
        "mean_read_length_bp": round(total_bases / count, 2) if count else 0,
        "N50_read_length_bp": n50,
    }
    print(f"  {component}: {count:,} retained reads; {total_bases:,} bases")
    return result, next_read_number


def simulate_all_samples(host_panel: Path) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    component_rows: list[dict[str, Any]] = []
    sample_rows: list[dict[str, Any]] = []

    for sample_index, sample in enumerate(SAMPLES):
        sid = sample["sample_id"]
        sample_type = sample["sample_type"]
        print(f"\nGenerating {sid} ({sample_type})")

        components: list[tuple[str, Path, float]] = []
        if sample["pathogen"]:
            pathogen = sample["pathogen"]
            pathogen_info = PATHOGENS[pathogen]
            pathogen_depth = sample["copies_per_ml"] * PATHOGEN_DEPTH_PER_COPY_PER_ML
            components.append((
                pathogen.replace(" ", "_"),
                BACTERIAL_DIR / pathogen_info["file"],
                pathogen_depth,
            ))

        if sample_type != "extraction_blank":
            components.append((
                "Staphylococcus_epidermidis_commensal",
                BACTERIAL_DIR / COMMENSAL["file"],
                COMMENSAL_DEPTH_X,
            ))
            components.append(("Homo_sapiens_host_panel", host_panel, HOST_PANEL_DEPTH_X))

        # The same simulated reagent contaminant is added to all seven samples.
        components.append((
            "Methylorubrum_extorquens_AM1_contaminant",
            BACTERIAL_DIR / CONTAMINANT["simulation_file"],
            CONTAMINANT_DEPTH_X,
        ))

        output_fastq = FASTQ_DIR / f"{sid}.fastq"
        read_number = 0
        sample_total_bases = 0

        with output_fastq.open("w", encoding="utf-8") as out:
            for component_index, (component, reference, depth) in enumerate(components):
                component_seed = SEED + sample_index * 10_000 + component_index * 101 + 17
                row, read_number = run_badread_component(
                    sid, component, reference, depth, component_seed, out, read_number
                )
                component_rows.append(row)
                sample_total_bases += row["bases_after_length_filter"]

        if not output_fastq.is_file() or output_fastq.stat().st_size == 0:
            raise RuntimeError(f"No FASTQ output generated for {sid}.")

        sample_rows.append({
            "sample_id": sid,
            "sample_type": sample_type,
            "read_count": read_number,
            "retained_bases": sample_total_bases,
            "fastq_file": str(output_fastq.relative_to(PROJECT)),
        })
        print(f"  TOTAL: {read_number:,} reads; {sample_total_bases:,} retained bases")

    write_tsv(
        SIMULATION_DIR / "component_yields.tsv",
        component_rows,
        [
            "sample_id", "component", "reference_file", "requested_depth_x", "seed",
            "reads_after_length_filter", "bases_after_length_filter",
            "minimum_read_length_bp", "maximum_read_length_bp",
            "mean_read_length_bp", "N50_read_length_bp",
        ],
    )
    write_tsv(
        SIMULATION_DIR / "sample_fastq_summary.tsv",
        sample_rows,
        ["sample_id", "sample_type", "read_count", "retained_bases", "fastq_file"],
    )
    return component_rows, sample_rows


def validate_fastqs() -> list[dict[str, Any]]:
    qc_rows: list[dict[str, Any]] = []
    for sample in SAMPLES:
        sid = sample["sample_id"]
        fastq = FASTQ_DIR / f"{sid}.fastq"
        if not fastq.is_file() or fastq.stat().st_size == 0:
            raise RuntimeError(f"Missing or empty FASTQ: {fastq}")

        lengths: list[int] = []
        total_bases = 0
        for record in SeqIO.parse(str(fastq), "fastq"):
            length = len(record.seq)
            if not MIN_READ_LENGTH <= length <= MAX_READ_LENGTH:
                raise RuntimeError(f"Read length {length} outside limits in {sid}.")
            lengths.append(length)
            total_bases += length

        if not lengths:
            raise RuntimeError(f"No reads in {fastq}")

        cumulative = 0
        n50 = 0
        for length in sorted(lengths, reverse=True):
            cumulative += length
            if cumulative >= total_bases / 2:
                n50 = length
                break

        qc_rows.append({
            "sample_id": sid,
            "sample_type": sample["sample_type"],
            "read_count": len(lengths),
            "total_bases": total_bases,
            "minimum_length_bp": min(lengths),
            "maximum_length_bp": max(lengths),
            "mean_length_bp": round(total_bases / len(lengths), 2),
            "N50_length_bp": n50,
            "file_size_bytes": fastq.stat().st_size,
        })

    write_tsv(
        SIMULATION_DIR / "fastq_qc.tsv",
        qc_rows,
        [
            "sample_id", "sample_type", "read_count", "total_bases",
            "minimum_length_bp", "maximum_length_bp", "mean_length_bp",
            "N50_length_bp", "file_size_bytes",
        ],
    )
    return qc_rows


def write_design_document(runtime_seconds: float, sample_rows: list[dict[str, Any]]) -> None:
    text = f"""BIOAI ONT SIMULATION DESIGN AND ASSUMPTIONS
============================================

Fixed seed: {SEED}
Seven samples: 3 positive, 3 healthy donors, 1 extraction blank.

S01: Staphylococcus aureus, 10 copies/mL; hard, low-load challenge candidate.
S02: Pseudomonas aeruginosa, 1,000 copies/mL.
S03: Klebsiella pneumoniae, 10,000 copies/mL.
S04-S06: healthy donors, no target pathogens.
S07: extraction blank, no biological host or commensal template.

Declared synthetic pathogen-depth calibration:
relative depth (x) = copies/mL * {PATHOGEN_DEPTH_PER_COPY_PER_ML}.
This is an arbitrary, documented simulation calibration, NOT a physical
conversion between plasma concentration and sequencing coverage. The
assignment does not provide plasma volume, extraction recovery, library
efficiency, or sequencing-yield parameters needed for such a conversion.

Background organisms:
- S. epidermidis at {COMMENSAL_DEPTH_X}x in the six plasma samples.
- Human GRCh38.p14-derived panel at {HOST_PANEL_DEPTH_X}x in the six plasma samples.
- This is coverage of the sampled 25-Mb panel, not coverage of the full human genome.
- Human panel: {HOST_WINDOW_COUNT} non-overlapping windows x {HOST_WINDOW_LENGTH:,} bp
  = {HOST_WINDOW_COUNT * HOST_WINDOW_LENGTH:,} bp, sampled from chromosomes 1-22 and X.
- The host panel is a subset, not the complete human genome in the read simulation.

Shared simulated reagent contamination:
- M. extorquens AM1 chromosome NC_012808.1 at {CONTAMINANT_DEPTH_X}x in all seven samples,
  including the extraction blank.
- All five AM1 replicons are documented in the manifest; only the chromosome
  is simulated. No plasmid copy-number assumptions are made.

ONT-style simulation:
- Badread error model: {ERROR_MODEL}.
- Badread Q-score model: {QSCORE_MODEL}.
- Identity distribution: {IDENTITY_MODEL} (mean, maximum, SD).
- Mean/stdev input fragment length: {READ_LENGTH_MEAN}/{READ_LENGTH_SD} bp.
- Retained FASTQ read lengths: {MIN_READ_LENGTH}-{MAX_READ_LENGTH} bp.
- The 92% identity setting is a deliberately degraded stress-test profile,
  not a measured clinical platform specification.

Hard case: S01 combines the 10-copies/mL target with a higher relative
abundance of the related S. epidermidis commensal. It is a low-load challenge
candidate, not a demonstrated analytical limit of detection.

Difficult case: S07 is a negative extraction blank containing the deliberately
introduced low-level M. extorquens contamination signal.

Ground truth records baseline sample contents before the separately
recorded post-design contamination step and sequencing/read generation.
The contamination schedule records the deliberate contaminant addition.

The 10-minute requirement must be assessed using the measured runtime
reported in the terminal and in run_metrics.txt. Runtime is not included
in deterministic design files because it varies between executions.
"""
    (SIMULATION_DIR / "README.txt").write_text(text, encoding="utf-8")


def write_checksums() -> None:
    files = sorted(
        [Path(__file__)]
        + list(FASTQ_DIR.glob("*.fastq"))
        + list(GROUND_TRUTH_DIR.glob("*.tsv"))
        + list(SIMULATION_DIR.glob("*.tsv"))
        + list(SIMULATION_DIR.glob("*.json"))
        + [p for p in SIMULATION_DIR.glob("*.txt") if p.name != "run_metrics.txt"]
    )
    lines = [f"{sha256_file(path)}  {path.relative_to(PROJECT)}" for path in files if path.is_file()]
    (SIMULATION_DIR / "OUTPUT_SHA256SUMS").write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Replace previously generated S01-S07 FASTQ files and simulator outputs.",
    )
    args = parser.parse_args()

    start = time.time()
    for directory in (FASTQ_DIR, SIMULATION_DIR, GROUND_TRUTH_DIR, LOG_DIR, TEMP_DIR):
        directory.mkdir(parents=True, exist_ok=True)

    expected_fastqs = [FASTQ_DIR / f"{sample['sample_id']}.fastq" for sample in SAMPLES]
    existing = [path for path in expected_fastqs if path.exists()]
    if existing and not args.overwrite:
        raise RuntimeError(
            "Existing S01-S07 FASTQ file(s) detected. To regenerate deliberately, "
            "rerun with --overwrite. No existing files were changed."
        )

    print("=" * 68)
    print("BIOAI ONT SEVEN-SAMPLE SIMULATOR")
    print("=" * 68)
    print(f"Project: {PROJECT}")
    print(f"Fixed seed: {SEED}")
    print(f"Badread model: {ERROR_MODEL}; identity: {IDENTITY_MODEL}")
    print(f"Retained read lengths: {MIN_READ_LENGTH}-{MAX_READ_LENGTH} bp")

    check_tools_and_references()

    # The seed determines human windows and each Badread component.
    # Ground truth is created before adding simulated contamination.
    create_ground_truth()
    host_panel = make_human_host_panel()

    for path in TEMP_DIR.glob("*.fastq"):
        path.unlink()
    for path in expected_fastqs:
        path.unlink(missing_ok=True)

    component_rows, sample_rows = simulate_all_samples(host_panel)
    qc_rows = validate_fastqs()
    runtime = time.time() - start

    parameters = {
        "seed": SEED,
        "sample_count": len(SAMPLES),
        "error_model": ERROR_MODEL,
        "qscore_model": QSCORE_MODEL,
        "identity_distribution_mean_max_sd": IDENTITY_MODEL,
        "read_length_input_mean_sd_bp": [READ_LENGTH_MEAN, READ_LENGTH_SD],
        "retained_read_length_range_bp": [MIN_READ_LENGTH, MAX_READ_LENGTH],
        "pathogen_depth_calibration": f"copies_per_ml * {PATHOGEN_DEPTH_PER_COPY_PER_ML}",
        "pathogen_depth_calibration_is_physical": False,
        "commensal_depth_x": COMMENSAL_DEPTH_X,
        "contaminant_depth_x": CONTAMINANT_DEPTH_X,
        "contaminant_simulation_accession": CONTAMINANT["simulation_accession"],
        "all_documented_AM1_replicons": CONTAMINANT["documented_replicons"],
        "host_panel_depth_x": HOST_PANEL_DEPTH_X,
        "host_panel_windows": HOST_WINDOW_COUNT,
        "host_window_length_bp": HOST_WINDOW_LENGTH,
        "host_panel_total_bp": HOST_WINDOW_COUNT * HOST_WINDOW_LENGTH,
        "runtime_is_recorded_separately": True,
        "sample_results": sample_rows,
        "component_results": component_rows,
        "fastq_qc": qc_rows,
    }
    (SIMULATION_DIR / "simulation_parameters.json").write_text(
        json.dumps(parameters, indent=2) + "\n", encoding="utf-8"
    )

    write_design_document(runtime, sample_rows)
    (SIMULATION_DIR / "run_metrics.txt").write_text(
        f"runtime_seconds\t{runtime:.2f}\n"
        f"runtime_minutes\t{runtime / 60:.2f}\n",
        encoding="utf-8",
    )
    write_checksums()

    shutil.rmtree(TEMP_DIR, ignore_errors=True)

    print("\n" + "=" * 68)
    print("SIMULATION COMPLETED")
    print("=" * 68)
    print(f"Runtime: {runtime:.2f} seconds ({runtime / 60:.2f} minutes)")
    print(f"FASTQ samples: {len(sample_rows)}")
    print(f"Ground truth: {GROUND_TRUTH_DIR / 'ground_truth.tsv'}")
    print(f"Contamination schedule: {GROUND_TRUTH_DIR / 'contamination_schedule.tsv'}")
    print(f"FASTQ QC: {SIMULATION_DIR / 'fastq_qc.tsv'}")
    print(f"Checksums: {SIMULATION_DIR / 'OUTPUT_SHA256SUMS'}")
    if runtime > 600:
        print("WARNING: Runtime exceeded the assignment's 10-minute target.")
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except Exception as exc:
        print(f"\nERROR: {exc}", file=sys.stderr)
        raise SystemExit(1)
