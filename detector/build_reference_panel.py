#!/usr/bin/env python3

import csv
import hashlib
import os
from pathlib import Path
from Bio import SeqIO

ROOT = Path(__file__).resolve().parents[1]

OUT = Path(
    os.environ.get(
        "REFERENCE_PANEL_OUT",
        str(ROOT / "detector" / "reference_panel")
    )
).resolve()

YIELDS = ROOT / "simulation" / "component_yields.tsv"

SOURCES = [
    (
        "Homo_sapiens_host_panel",
        "Homo sapiens",
        "host_background",
        "GCF_000001405.40",
        "simulation/human_host_windows.fna",
    ),
    (
        "Klebsiella_pneumoniae",
        "Klebsiella pneumoniae",
        "target_pathogen",
        "NC_009648.1",
        "references/bacteria/Klebsiella_pneumoniae_MGH78578_NC_009648.1.fna",
    ),
    (
        "Pseudomonas_aeruginosa",
        "Pseudomonas aeruginosa",
        "target_pathogen",
        "NC_002516.2",
        "references/bacteria/Pseudomonas_aeruginosa_PAO1_NC_002516.2.fna",
    ),
    (
        "Staphylococcus_aureus",
        "Staphylococcus aureus",
        "target_pathogen",
        "NC_007793.1",
        "references/bacteria/Staphylococcus_aureus_USA300_FPR3757_NC_007793.1.fna",
    ),
    (
        "Staphylococcus_epidermidis_commensal",
        "Staphylococcus epidermidis",
        "commensal_near_neighbour",
        "NC_004461.1",
        "references/bacteria/Staphylococcus_epidermidis_ATCC12228_NC_004461.1.fna",
    ),
    (
        "Methylorubrum_extorquens_AM1_contaminant",
        "Methylorubrum extorquens AM1",
        "simulated_reagent_contaminant",
        "NC_012808.1",
        "references/bacteria/Methylorubrum_extorquens_AM1_NC_012808.1.fna",
    ),
]

def sequence_hash(seq):
    return hashlib.sha256(
        str(seq).upper().encode()
    ).hexdigest()

with YIELDS.open(newline="") as handle:
    yield_rows = list(csv.DictReader(handle, delimiter="\t"))

yield_sources = {}

for row in yield_rows:
    component = row["component"]
    yield_sources.setdefault(component, set()).add(
        row["reference_file"]
    )

expected = {item[0] for item in SOURCES}

if set(yield_sources) != expected:
    raise ValueError(
        f"Component mismatch: {sorted(yield_sources)}"
    )

for component, _, _, _, relative_path in SOURCES:
    if yield_sources[component] != {relative_path}:
        raise ValueError(
            f"Unexpected source path for {component}: "
            f"{yield_sources[component]}"
        )

OUT.mkdir(parents=True, exist_ok=True)

fasta_tmp = OUT / "combined_sources.fna.tmp"
map_tmp = OUT / "reference_id_map.tsv.tmp"

mapping = []
sequence_count = 0
component_counts = {}

with fasta_tmp.open("w") as fasta:
    for component, organism, role, accession, relative_path in SOURCES:

        source = ROOT / relative_path

        if not source.is_file():
            raise FileNotFoundError(source)

        count = 0

        for record in SeqIO.parse(str(source), "fasta"):
            count += 1
            sequence_count += 1

            ref_id = f"REF{sequence_count:06d}"

            mapping.append({
                "reference_id": ref_id,
                "component": component,
                "organism": organism,
                "role": role,
                "reference_accession": accession,
                "source_sequence_id": record.id,
                "source_reference_file": relative_path,
                "sequence_length_bp": len(record.seq),
                "sequence_sha256": sequence_hash(record.seq),
            })

            record.id = ref_id
            record.name = ref_id
            record.description = ref_id

            SeqIO.write(record, fasta, "fasta")

        if count == 0:
            raise ValueError(f"No sequences found: {source}")

        component_counts[component] = count

fields = [
    "reference_id",
    "component",
    "organism",
    "role",
    "reference_accession",
    "source_sequence_id",
    "source_reference_file",
    "sequence_length_bp",
    "sequence_sha256",
]

with map_tmp.open("w", newline="") as handle:
    writer = csv.DictWriter(
        handle,
        fieldnames=fields,
        delimiter="\t",
        lineterminator="\n",
    )
    writer.writeheader()
    writer.writerows(mapping)

fasta_tmp.replace(OUT / "combined_sources.fna")
map_tmp.replace(OUT / "reference_id_map.tsv")

print("PANEL BUILD SUMMARY")

for component, count in sorted(component_counts.items()):
    print(f"{component}: {count}")

print("Total reference sequences:", sequence_count)

if component_counts["Homo_sapiens_host_panel"] != 100:
    raise ValueError("Expected exactly 100 holdout host windows")

if sequence_count != 105:
    raise ValueError("Expected exactly 105 total references")

print("PASS: 105 reference sequences generated.")
