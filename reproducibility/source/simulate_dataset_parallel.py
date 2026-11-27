#!/usr/bin/env python3
"""Parallel, reproducible regeneration wrapper for the BioAI ONT simulator.

This wrapper imports the existing simulation/simulate_dataset.py, keeps its
scientific configuration and validators, and redirects all generated outputs
into a new, separate output directory. It runs independent Badread components
concurrently and divides the S03 K. pneumoniae 10x request into four 2.5x
sub-runs. Sub-run seeds are deterministic and recorded in a manifest.

The regenerated reads are not byte-identical to the original serial S03
Klebsiella reads, but their aggregate requested depth and Badread settings are
preserved. Existing project FASTQs are never overwritten by this wrapper.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import re
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Any

from Bio import SeqIO


PROJECT = Path(__file__).resolve().parent
SOURCE_SCRIPT = PROJECT / "simulation" / "simulate_dataset.py"
SCRIPT_PATH = Path(__file__).resolve()
DEFAULT_OUTDIR = "parallel_regeneration_trial_01"
KLEBSIELLA_SPLITS = 4


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def load_serial_module():
    if not SOURCE_SCRIPT.is_file():
        raise FileNotFoundError(f"Original simulator not found: {SOURCE_SCRIPT}")
    spec = importlib.util.spec_from_file_location("bioai_serial_simulator", SOURCE_SCRIPT)
    if spec is None or spec.loader is None:
        raise RuntimeError("Could not load the original simulator module.")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def build_component_plan(mod) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    """Reproduce the original component order, seeds and depths."""
    jobs: list[dict[str, Any]] = []
    component_groups: list[dict[str, Any]] = []

    for sample_index, sample in enumerate(mod.SAMPLES):
        sid = sample["sample_id"]
        components: list[tuple[str, Path, float]] = []

        if sample["pathogen"]:
            pathogen = sample["pathogen"]
            pathogen_info = mod.PATHOGENS[pathogen]
            pathogen_depth = sample["copies_per_ml"] * mod.PATHOGEN_DEPTH_PER_COPY_PER_ML
            components.append((
                pathogen.replace(" ", "_"),
                mod.BACTERIAL_DIR / pathogen_info["file"],
                pathogen_depth,
            ))

        if sample["sample_type"] != "extraction_blank":
            components.append((
                "Staphylococcus_epidermidis_commensal",
                mod.BACTERIAL_DIR / mod.COMMENSAL["file"],
                mod.COMMENSAL_DEPTH_X,
            ))
            components.append((
                "Homo_sapiens_host_panel",
                None,  # Filled with the generated host panel below.
                mod.HOST_PANEL_DEPTH_X,
            ))

        components.append((
            "Methylorubrum_extorquens_AM1_contaminant",
            mod.BACTERIAL_DIR / mod.CONTAMINANT["simulation_file"],
            mod.CONTAMINANT_DEPTH_X,
        ))

        for component_index, (component, reference, depth) in enumerate(components):
            base_seed = mod.SEED + sample_index * 10_000 + component_index * 101 + 17
            parts = (
                KLEBSIELLA_SPLITS
                if sid == "S03" and component == "Klebsiella_pneumoniae"
                else 1
            )
            group = {
                "sample_id": sid,
                "sample_index": sample_index,
                "sample_type": sample["sample_type"],
                "component": component,
                "component_index": component_index,
                "reference": reference,
                "requested_depth_x": float(depth),
                "base_seed": int(base_seed),
                "parts": parts,
                "jobs": [],
            }
            component_groups.append(group)

            for part_index in range(parts):
                if parts == 1:
                    part_seed = base_seed
                else:
                    # Fixed and distinct seeds for independently generated
                    # fractions of the original component depth.
                    part_seed = base_seed + (part_index + 1) * 1_000_003
                safe_component = re.sub(r"[^A-Za-z0-9_]+", "_", component)
                part_tag = f"part{part_index + 1:02d}"
                raw_fastq = mod.TEMP_DIR / f"{sid}_{safe_component}_{part_tag}.fastq"
                log_file = mod.LOG_DIR / f"badread_{sid}_{safe_component}_{part_tag}.log"
                job = {
                    "sample_id": sid,
                    "component": component,
                    "reference": reference,
                    "depth_x": float(depth) / parts,
                    "requested_depth_x": float(depth),
                    "seed": int(part_seed),
                    "base_seed": int(base_seed),
                    "part_index": part_index,
                    "parts": parts,
                    "raw_fastq": raw_fastq,
                    "log_file": log_file,
                    "group": group,
                }
                group["jobs"].append(job)
                jobs.append(job)

    return jobs, component_groups


def run_badread_job(mod, job: dict[str, Any]) -> dict[str, Any]:
    """Run one independent Badread process, writing raw FASTQ and stderr log."""
    command = [
        "badread", "simulate",
        "--reference", str(job["reference"]),
        "--quantity", f"{job['depth_x']:.6f}x",
        "--length", f"{mod.READ_LENGTH_MEAN},{mod.READ_LENGTH_SD}",
        "--identity", mod.IDENTITY_MODEL,
        "--error_model", mod.ERROR_MODEL,
        "--qscore_model", mod.QSCORE_MODEL,
        "--seed", str(job["seed"]),
        "--junk_reads", "1",
        "--random_reads", "1",
        "--chimeras", "1",
    ]
    with job["raw_fastq"].open("w", encoding="utf-8") as out, job["log_file"].open(
        "w", encoding="utf-8"
    ) as log:
        mod.run_checked(command, stdout=out, stderr=log)
    return job


def write_parallel_manifest(mod, jobs: list[dict[str, Any]], workers: int) -> None:
    manifest = {
        "execution_mode": "parallel independent Badread subprocesses",
        "worker_count": workers,
        "sample_count": len(mod.SAMPLES),
        "original_simulator": str(SOURCE_SCRIPT.relative_to(PROJECT)),
        "original_simulator_sha256": sha256_file(SOURCE_SCRIPT),
        "parallel_wrapper": str(SCRIPT_PATH.relative_to(PROJECT)),
        "parallel_wrapper_sha256": sha256_file(SCRIPT_PATH),
        "component_split": {
            "sample_id": "S03",
            "component": "Klebsiella_pneumoniae",
            "original_requested_depth_x": 10.0,
            "subrun_count": KLEBSIELLA_SPLITS,
            "subrun_depth_x_each": 10.0 / KLEBSIELLA_SPLITS,
            "seed_rule": "base_seed + (part_index_1_based * 1000003)",
        },
        "seed_policy": (
            "Unsplit components retain the original serial component seed. "
            "The split S03 Klebsiella component uses four deterministic, distinct seeds."
        ),
        "badread_parameters": {
            "length": [mod.READ_LENGTH_MEAN, mod.READ_LENGTH_SD],
            "identity": mod.IDENTITY_MODEL,
            "error_model": mod.ERROR_MODEL,
            "qscore_model": mod.QSCORE_MODEL,
            "junk_reads_percent": 1,
            "random_reads_percent": 1,
            "chimeras_percent": 1,
            "retained_length_bp": [mod.MIN_READ_LENGTH, mod.MAX_READ_LENGTH],
        },
        "jobs": [
            {
                "sample_id": j["sample_id"],
                "component": j["component"],
                "part": j["part_index"] + 1,
                "parts": j["parts"],
                "subrun_depth_x": j["depth_x"],
                "original_component_depth_x": j["requested_depth_x"],
                "seed": j["seed"],
                "log_file": str(j["log_file"].relative_to(PROJECT)),
            }
            for j in jobs
        ],
        "interpretation": (
            "The four S03 Klebsiella sub-runs have aggregate requested depth 10x. "
            "The generated reads are not byte-identical to the original single-run "
            "10x simulation; random reads differ, while the stated aggregate design "
            "and Badread model parameters are retained."
        ),
    }
    manifest_path = mod.SIMULATION_DIR / "parallel_execution_manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")


def parallel_simulate_all_samples(mod, host_panel: Path, workers: int):
    jobs, groups = build_component_plan(mod)

    # Resolve the host-panel reference in both the job records
    # and the component groups used during FASTQ merging.
    for group in groups:
        if group["reference"] is None:
            group["reference"] = host_panel

    for job in jobs:
        if job["reference"] is None:
            job["reference"] = host_panel

    # Longest jobs first improves utilisation. Final FASTQ merging remains
    # in the original sample/component/partition order below.
    def estimated_cost(job):
        if job["component"] == "Homo_sapiens_host_panel":
            return 250
        if job["sample_id"] == "S03" and job["component"] == "Klebsiella_pneumoniae":
            return 608 / KLEBSIELLA_SPLITS
        if job["component"] == "Pseudomonas_aeruginosa":
            return 70
        if job["component"] == "Klebsiella_pneumoniae":
            return 608
        return 5

    scheduled = sorted(
        jobs,
        key=lambda j: (estimated_cost(j), j["sample_id"], j["component"], j["part_index"]),
        reverse=True,
    )
    print(f"\nLaunching {len(jobs)} Badread jobs with {workers} concurrent workers.")
    print(
        f"S03 Klebsiella: {KLEBSIELLA_SPLITS} x "
        f"{10.0 / KLEBSIELLA_SPLITS:.2f}x = 10.00x aggregate requested depth."
    )

    completed = 0
    with ThreadPoolExecutor(max_workers=workers) as pool:
        future_map = {pool.submit(run_badread_job, mod, job): job for job in scheduled}
        for future in as_completed(future_map):
            job = future.result()
            completed += 1
            print(
                f"[{completed}/{len(jobs)}] completed "
                f"{job['sample_id']} {job['component']} "
                f"part {job['part_index'] + 1}/{job['parts']}"
            )

    component_rows: list[dict[str, Any]] = []
    sample_rows: list[dict[str, Any]] = []

    # `groups` preserves the original component order per sample. FASTQ
    # records are merged in that order, and split parts are merged 1..N.
    groups_by_sample: dict[str, list[dict[str, Any]]] = {}
    for group in groups:
        groups_by_sample.setdefault(group["sample_id"], []).append(group)

    for sample in mod.SAMPLES:
        sid = sample["sample_id"]
        read_number = 0
        sample_total_bases = 0
        sample_total_reads = 0
        output_fastq = mod.FASTQ_DIR / f"{sid}.fastq"

        with output_fastq.open("w", encoding="utf-8") as out:
            for group in groups_by_sample[sid]:
                lengths: list[int] = []
                total_bases = 0
                count = 0
                for job in sorted(group["jobs"], key=lambda j: j["part_index"]):
                    raw_fastq = job["raw_fastq"]
                    for record in SeqIO.parse(str(raw_fastq), "fastq"):
                        length = len(record.seq)
                        if not mod.MIN_READ_LENGTH <= length <= mod.MAX_READ_LENGTH:
                            continue
                        read_number += 1
                        record.id = f"{sid}_read_{read_number:08d}"
                        record.name = record.id
                        record.description = record.id
                        SeqIO.write(record, out, "fastq")
                        count += 1
                        total_bases += length
                        lengths.append(length)
                    raw_fastq.unlink(missing_ok=True)

                n50 = 0
                cumulative = 0
                for length in sorted(lengths, reverse=True):
                    cumulative += length
                    if cumulative >= total_bases / 2:
                        n50 = length
                        break

                reference = group["reference"]
                component_rows.append({
                    "sample_id": sid,
                    "component": group["component"],
                    "reference_file": str(reference.relative_to(mod.PROJECT)),
                    "requested_depth_x": group["requested_depth_x"],
                    # For a split component this is the base/original seed;
                    # the exact sub-run seeds are in parallel_execution_manifest.json.
                    "seed": group["base_seed"],
                    "reads_after_length_filter": count,
                    "bases_after_length_filter": total_bases,
                    "minimum_read_length_bp": min(lengths) if lengths else 0,
                    "maximum_read_length_bp": max(lengths) if lengths else 0,
                    "mean_read_length_bp": round(total_bases / count, 2) if count else 0,
                    "N50_read_length_bp": n50,
                })
                sample_total_reads += count
                sample_total_bases += total_bases

        if not output_fastq.is_file() or output_fastq.stat().st_size == 0:
            raise RuntimeError(f"No FASTQ output generated for {sid}.")

        sample_rows.append({
            "sample_id": sid,
            "sample_type": sample["sample_type"],
            "read_count": sample_total_reads,
            "retained_bases": sample_total_bases,
            "fastq_file": str(output_fastq.relative_to(mod.PROJECT)),
        })
        print(f"Merged {sid}: {sample_total_reads:,} reads; {sample_total_bases:,} bases")

    mod.write_tsv(
        mod.SIMULATION_DIR / "component_yields.tsv",
        component_rows,
        [
            "sample_id", "component", "reference_file", "requested_depth_x", "seed",
            "reads_after_length_filter", "bases_after_length_filter",
            "minimum_read_length_bp", "maximum_read_length_bp",
            "mean_read_length_bp", "N50_read_length_bp",
        ],
    )
    mod.write_tsv(
        mod.SIMULATION_DIR / "sample_fastq_summary.tsv",
        sample_rows,
        ["sample_id", "sample_type", "read_count", "retained_bases", "fastq_file"],
    )
    write_parallel_manifest(mod, jobs, workers)
    return component_rows, sample_rows


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=4, help="Concurrent Badread processes (default: 4).")
    parser.add_argument(
        "--outdir",
        default=DEFAULT_OUTDIR,
        help=f"New output directory under the project root (default: {DEFAULT_OUTDIR}).",
    )
    args = parser.parse_args()

    if args.workers < 1 or args.workers > 8:
        parser.error("--workers must be between 1 and 8 on this VM.")

    wall_start = time.perf_counter()
    mod = load_serial_module()

    out_root = (PROJECT / args.outdir).resolve()
    try:
        out_root.relative_to(PROJECT.resolve())
    except ValueError:
        parser.error("--outdir must resolve to a directory inside the project root.")
    if out_root == PROJECT.resolve():
        parser.error("--outdir cannot be the project root.")
    if out_root.exists() and any(out_root.iterdir()):
        parser.error(f"Output directory already exists and is not empty: {out_root}")

    # Redirect every generated output. Input references remain in the original
    # project reference directory. The validated serial dataset is untouched.
    mod.FASTQ_DIR = out_root / "fastq"
    mod.SIMULATION_DIR = out_root / "simulation"
    mod.GROUND_TRUTH_DIR = out_root / "ground_truth"
    mod.LOG_DIR = out_root / "logs"
    mod.TEMP_DIR = mod.SIMULATION_DIR / "_badread_temp"

    for directory in (mod.FASTQ_DIR, mod.SIMULATION_DIR, mod.GROUND_TRUTH_DIR, mod.LOG_DIR, mod.TEMP_DIR):
        directory.mkdir(parents=True, exist_ok=True)

    mod.simulate_all_samples = lambda host_panel: parallel_simulate_all_samples(mod, host_panel, args.workers)

    print("=" * 72)
    print("BIOAI ONT PARALLEL DATASET REGENERATION")
    print("=" * 72)
    print(f"Original project: {PROJECT}")
    print(f"Separate output:  {out_root}")
    print(f"Workers:          {args.workers}")
    print("Original serial simulator and existing validated outputs will not be modified.")

    old_argv = sys.argv[:]
    try:
        sys.argv = [str(SOURCE_SCRIPT)]  # the original main() accepts no wrapper arguments
        result = mod.main()
    finally:
        sys.argv = old_argv

    wall_seconds = time.perf_counter() - wall_start
    metrics = mod.SIMULATION_DIR / "run_metrics.txt"
    if metrics.exists():
        with metrics.open("a", encoding="utf-8") as handle:
            handle.write(f"wall_clock_total_seconds\t{wall_seconds:.2f}\n")
            handle.write(f"wall_clock_total_minutes\t{wall_seconds / 60:.2f}\n")
            handle.write("wall_clock_scope\tparallel wrapper through validation, metadata and checksums\n")

    print("\n" + "=" * 72)
    print("PARALLEL REGENERATION FINISHED")
    print(f"Complete wall-clock runtime: {wall_seconds:.2f} seconds ({wall_seconds / 60:.2f} minutes)")
    print(f"Output directory: {out_root}")
    print("Use wall_clock_total_seconds for the complete regeneration timing.")
    if wall_seconds > 600:
        print("WARNING: Complete regeneration exceeded the 600-second requirement.")
    else:
        print("PASS: Complete regeneration finished within 600 seconds; QC must still be reviewed.")
    print("=" * 72)
    return int(result or 0)


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        raise
