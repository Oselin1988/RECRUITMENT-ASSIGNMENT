#!/usr/bin/env python3
"""Competitive ONT read-mapping detector for the BioAI assignment.

The detection stage does not consult ground truth. Ground truth is loaded only
after calls are generated, for evaluation output.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import os
import re
import shutil
import subprocess
import sys
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Tuple

SAMPLES = [f"S{i:02d}" for i in range(1, 8)]
PATHOGENS = [
    "Klebsiella pneumoniae",
    "Pseudomonas aeruginosa",
    "Staphylococcus aureus",
]
CONTROL_SAMPLES = ["S04", "S05", "S06", "S07"]
CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")


def run_checked(command: List[str], *, stdout=None, stderr=None, stdin=None) -> subprocess.CompletedProcess:
    return subprocess.run(command, stdout=stdout, stderr=stderr, stdin=stdin, check=True)


def read_tsv(path: Path) -> Tuple[List[str], List[dict]]:
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        rows = list(reader)
        return list(reader.fieldnames or []), rows


def write_tsv(path: Path, fieldnames: List[str], rows: Iterable[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def read_fastq_lengths(path: Path) -> Dict[str, int]:
    """Read four-line FASTQ, checking record structure and unique read IDs."""
    lengths: Dict[str, int] = {}
    with path.open() as handle:
        line_no = 0
        while True:
            header = handle.readline()
            if not header:
                break
            seq = handle.readline()
            plus = handle.readline()
            qual = handle.readline()
            line_no += 4
            if not seq or not plus or not qual:
                raise ValueError(f"Truncated FASTQ record near line {line_no - 3}: {path}")
            header = header.rstrip("\r\n")
            seq = seq.rstrip("\r\n")
            plus = plus.rstrip("\r\n")
            qual = qual.rstrip("\r\n")
            if not header.startswith("@") or not plus.startswith("+"):
                raise ValueError(f"Malformed FASTQ record near line {line_no - 3}: {path}")
            if len(seq) != len(qual):
                raise ValueError(f"Sequence/quality length mismatch for {header}: {path}")
            read_id = header[1:].split()[0]
            if read_id in lengths:
                raise ValueError(f"Duplicate FASTQ read ID {read_id} in {path}")
            lengths[read_id] = len(seq)
    if not lengths:
        raise ValueError(f"No reads found in {path}")
    return lengths


def load_reference_map(path: Path) -> Dict[str, dict]:
    _, rows = read_tsv(path)
    needed = {"reference_id", "organism", "role", "reference_accession", "component"}
    if not rows or not needed.issubset(rows[0]):
        raise ValueError(f"Reference map is missing required columns: {sorted(needed)}")
    result = {}
    for row in rows:
        result[row["reference_id"]] = row
    return result


def cigar_metrics(cigar: str, read_length: int, nm: Optional[int]) -> Tuple[float, float, int]:
    """Return aligned-query fraction, approximate identity, aligned query bases."""
    if cigar == "*" or read_length <= 0:
        return 0.0, 0.0, 0
    ops = [(int(n), op) for n, op in CIGAR_RE.findall(cigar)]
    if not ops:
        return 0.0, 0.0, 0
    aligned_query = sum(n for n, op in ops if op in "MI=X")
    deletions = sum(n for n, op in ops if op == "D")
    eq_matches = sum(n for n, op in ops if op == "=")
    x_mismatches = sum(n for n, op in ops if op == "X")
    m_bases = sum(n for n, op in ops if op == "M")
    insertions = sum(n for n, op in ops if op == "I")

    qcov = min(1.0, aligned_query / read_length)
    if eq_matches + x_mismatches > 0 and m_bases == 0:
        matches = eq_matches
    elif nm is not None:
        # NM counts mismatches + inserted + deleted bases. This also supports
        # legacy CIGAR M records where matches and mismatches are not separated.
        matches = max(0, aligned_query - nm + deletions)
    else:
        matches = eq_matches
    denominator = aligned_query + deletions
    identity = (matches / denominator) if denominator else 0.0
    return qcov, max(0.0, min(1.0, identity)), aligned_query


def align_sample(
    sample: str,
    fastq: Path,
    index: Path,
    bam: Path,
    log_path: Path,
    threads: int,
) -> None:
    """Run minimap2 with the same competitive settings as the pilot, then BAM."""
    bam.parent.mkdir(parents=True, exist_ok=True)
    cmd = [
        "minimap2", "-ax", "map-ont",
        "--secondary=yes", "-N", "20", "-p", "0.5",
        "--eqx", "--MD", "-t", str(threads),
        str(index), str(fastq),
    ]
    with log_path.open("w") as log_handle:
        mapper = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=log_handle)
        assert mapper.stdout is not None
        converter = subprocess.run(
            ["samtools", "view", "-b", "-o", str(bam), "-"],
            stdin=mapper.stdout,
            stdout=subprocess.DEVNULL,
            stderr=log_handle,
        )
        mapper.stdout.close()
        mapper_code = mapper.wait()
        if mapper_code != 0:
            raise RuntimeError(f"minimap2 failed for {sample}; see {log_path}")
        if converter.returncode != 0:
            raise RuntimeError(f"samtools BAM conversion failed for {sample}; see {log_path}")
    run_checked(["samtools", "quickcheck", str(bam)])


def parse_primary_alignments(
    bam: Path,
    read_lengths: Dict[str, int],
    ref_map: Dict[str, dict],
) -> Dict[str, dict]:
    """Return one primary alignment record per read; missing records stay unmapped."""
    proc = subprocess.Popen(
        ["samtools", "view", str(bam)],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        bufsize=1,
    )
    assert proc.stdout is not None
    assignments: Dict[str, dict] = {}
    for line in proc.stdout:
        fields = line.rstrip("\n").split("\t")
        if len(fields) < 11:
            continue
        read_id = fields[0]
        flag = int(fields[1])
        # Ignore unmapped, secondary and supplementary records for read attribution.
        if flag & (4 | 256 | 2048):
            continue
        if read_id not in read_lengths:
            raise ValueError(f"BAM read {read_id} is absent from FASTQ {bam}")
        tags = {}
        for tag in fields[11:]:
            parts = tag.split(":", 2)
            if len(parts) == 3:
                tags[parts[0]] = parts[2]
        ref_id = fields[2]
        ref = ref_map.get(ref_id)
        nm = int(tags["NM"]) if "NM" in tags else None
        alignment_score = int(tags["AS"]) if "AS" in tags else None
        qcov, identity, aligned_bases = cigar_metrics(fields[5], read_lengths[read_id], nm)
        if ref is None:
            organism, role, accession = "unknown", "unknown", ""
        else:
            organism, role, accession = ref["organism"], ref["role"], ref["reference_accession"]
        assignments[read_id] = {
            "reference_id": ref_id,
            "organism": organism,
            "role": role,
            "accession": accession,
            "mapq": int(fields[4]),
            "alignment_score": alignment_score,
            "edit_distance": nm,
            "query_coverage": qcov,
            "identity": identity,
            "aligned_query_bases": aligned_bases,
            "cigar": fields[5],
        }
    proc.stdout.close()
    stderr = proc.stderr.read() if proc.stderr else ""
    code = proc.wait()
    if code != 0:
        raise RuntimeError(f"samtools view failed for {bam}: {stderr[-2000:]}")
    return assignments


def metric_values(truth: List[int], pred: List[int]) -> dict:
    tp = sum(t == 1 and p == 1 for t, p in zip(truth, pred))
    tn = sum(t == 0 and p == 0 for t, p in zip(truth, pred))
    fp = sum(t == 0 and p == 1 for t, p in zip(truth, pred))
    fn = sum(t == 1 and p == 0 for t, p in zip(truth, pred))
    precision = tp / (tp + fp) if tp + fp else 0.0
    recall = tp / (tp + fn) if tp + fn else 0.0
    specificity = tn / (tn + fp) if tn + fp else 0.0
    npv = tn / (tn + fn) if tn + fn else 0.0
    f1 = (2 * precision * recall / (precision + recall)) if precision + recall else 0.0
    accuracy = (tp + tn) / len(truth) if truth else 0.0
    balanced = (recall + specificity) / 2 if (tp + fn) and (tn + fp) else 0.0
    denom = math.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    mcc = ((tp * tn - fp * fn) / denom) if denom else 0.0
    return {
        "n": len(truth), "TP": tp, "FP": fp, "TN": tn, "FN": fn,
        "sensitivity": recall, "specificity": specificity,
        "precision_PPV": precision, "NPV": npv, "F1": f1,
        "accuracy": accuracy, "balanced_accuracy": balanced, "MCC": mcc,
    }


def fmt(value):
    if value is None:
        return ""
    if isinstance(value, float):
        return f"{value:.5f}"
    return value


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", type=Path, default=Path.cwd(), help="BioAI_ONT_Assignment project directory")
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--min-mapq", type=int, default=20)
    parser.add_argument("--min-query-coverage", type=float, default=0.50)
    parser.add_argument("--min-identity", type=float, default=0.75)
    parser.add_argument("--min-support", type=int, default=2)
    parser.add_argument("--overwrite", action="store_true")
    parser.add_argument(
        "--reuse-alignments-from", type=Path, default=None,
        help="Reuse completed sample BAM files from this directory.",
    )
    args = parser.parse_args()

    project = args.project.resolve()
    fastq_dir = project / "fastq"
    index = project / "detector" / "reference_panel" / "combined_sources.mmi"
    map_path = project / "detector" / "reference_panel" / "reference_id_map.tsv"
    truth_path = project / "step1_corrected_truth" / "ground_truth.tsv"
    outdir = project / "detector" / "step2_results_reused_bams"

    if args.threads < 1 or args.min_support < 1:
        parser.error("--threads and --min-support must be positive")
    if not (0 <= args.min_query_coverage <= 1 and 0 <= args.min_identity <= 1):
        parser.error("coverage and identity thresholds must be between 0 and 1")
    for executable in ("minimap2", "samtools"):
        if shutil.which(executable) is None:
            raise SystemExit(f"Required executable not found on PATH: {executable}")
    for required in (fastq_dir, index, map_path, truth_path):
        if not required.exists():
            raise SystemExit(f"Required input does not exist: {required}")

    if outdir.exists():
        if not args.overwrite:
            raise SystemExit(f"Output directory exists: {outdir}. Re-run with --overwrite to replace it.")
        shutil.rmtree(outdir)
    (outdir / "alignments").mkdir(parents=True)
    (outdir / "logs").mkdir(parents=True)

    ref_map = load_reference_map(map_path)
    fastq_lengths: Dict[str, Dict[str, int]] = {}
    assignments_by_sample: Dict[str, Dict[str, dict]] = {}
    raw_target_counts = {s: Counter() for s in SAMPLES}
    high_target_counts = {s: Counter() for s in SAMPLES}
    role_counts = {s: Counter() for s in SAMPLES}
    read_rows = []

    print("[1/5] Competitive mapping of seven FASTQ samples")
    for sample in SAMPLES:
        fastq = fastq_dir / f"{sample}.fastq"
        if not fastq.exists():
            raise SystemExit(f"Missing sample FASTQ: {fastq}")
        lengths = read_fastq_lengths(fastq)
        fastq_lengths[sample] = lengths
        if args.reuse_alignments_from is not None:
            bam = args.reuse_alignments_from.resolve() / f"{sample}.bam"
            if not bam.is_file():
                raise SystemExit(f"Missing reusable BAM: {bam}")
            print(
                f"  {sample}: {len(lengths):,} reads; "
                f"reusing completed BAM",
                flush=True,
            )
        else:
            bam = outdir / "alignments" / f"{sample}.bam"
            log = outdir / "logs" / f"{sample}.minimap2.log"
            print(f"  {sample}: {len(lengths):,} reads; mapping", flush=True)
            align_sample(sample, fastq, index, bam, log, args.threads)

        assigned = parse_primary_alignments(bam, lengths, ref_map)
        assignments_by_sample[sample] = assigned

        for read_id, read_len in lengths.items():
            aln = assigned.get(read_id)
            if aln is None:
                row = {
                    "sample_id": sample, "read_id": read_id, "read_length": read_len,
                    "reference_id": "", "organism": "unmapped", "role": "unmapped",
                    "reference_accession": "", "MAPQ": 0, "AS": "", "NM": "",
                    "query_coverage": 0.0, "approx_identity": 0.0,
                    "high_confidence_alignment": 0, "decision_reason": "unmapped",
                }
                read_rows.append(row)
                role_counts[sample]["unmapped"] += 1
                continue

            role_counts[sample][aln["role"]] += 1
            if aln["role"] == "target_pathogen" and aln["organism"] in PATHOGENS:
                raw_target_counts[sample][aln["organism"]] += 1

            passes = (
                aln["mapq"] >= args.min_mapq
                and aln["query_coverage"] >= args.min_query_coverage
                and aln["identity"] >= args.min_identity
            )
            reason = "pass" if passes else ";".join(
                name for condition, name in [
                    (aln["mapq"] < args.min_mapq, "low_MAPQ"),
                    (aln["query_coverage"] < args.min_query_coverage, "low_query_coverage"),
                    (aln["identity"] < args.min_identity, "low_identity"),
                ] if condition
            )
            if passes and aln["role"] == "target_pathogen" and aln["organism"] in PATHOGENS:
                high_target_counts[sample][aln["organism"]] += 1

            read_rows.append({
                "sample_id": sample, "read_id": read_id, "read_length": read_len,
                "reference_id": aln["reference_id"], "organism": aln["organism"],
                "role": aln["role"], "reference_accession": aln["accession"],
                "MAPQ": aln["mapq"], "AS": aln["alignment_score"],
                "NM": aln["edit_distance"],
                "query_coverage": fmt(aln["query_coverage"]),
                "approx_identity": fmt(aln["identity"]),
                "high_confidence_alignment": int(passes),
                "decision_reason": reason,
            })

    print("[2/5] Calibrating pathogen-specific thresholds from negative controls")
    threshold_rows = []
    operational_threshold = {}
    for pathogen in PATHOGENS:
        counts = {s: high_target_counts[s][pathogen] for s in CONTROL_SAMPLES}
        max_background = max(counts.values()) if counts else 0
        threshold = max(args.min_support, max_background + 1)
        operational_threshold[pathogen] = threshold
        threshold_rows.append({
            "pathogen": pathogen,
            "negative_controls": ",".join(CONTROL_SAMPLES),
            "control_support_counts": ";".join(f"{s}:{counts[s]}" for s in CONTROL_SAMPLES),
            "maximum_negative_control_count": max_background,
            "minimum_independent_read_support": args.min_support,
            "operational_threshold_reads": threshold,
        })

    # Ground truth is loaded only after reads have been mapped, filtered and calls calibrated.
    print("[3/5] Generating 21 sample-by-pathogen calls")
    _, truth_rows = read_tsv(truth_path)
    truth = {}
    for row in truth_rows:
        if row["organism"] in PATHOGENS:
            truth[(row["sample_id"], row["organism"])] = int(row["present"])
    expected_keys = {(s, p) for s in SAMPLES for p in PATHOGENS}
    if set(truth) != expected_keys:
        raise ValueError("Corrected truth does not contain exactly the expected 21 sample-pathogen records")

    call_rows = []
    pooled_truth, pooled_cv_pred = [], []
    eval_by_pathogen = defaultdict(lambda: ([], []))
    sample_metrics_rows = []
    for sample in SAMPLES:
        for pathogen in PATHOGENS:
            n_support = high_target_counts[sample][pathogen]
            op_threshold = operational_threshold[pathogen]
            op_call = int(n_support >= op_threshold)
            # Cross-fit the four negative controls: a control's own count is excluded
            # when evaluating its call. Infection samples use controls only.
            if sample in CONTROL_SAMPLES:
                other_controls = [c for c in CONTROL_SAMPLES if c != sample]
                max_other = max(high_target_counts[c][pathogen] for c in other_controls)
                eval_threshold = max(args.min_support, max_other + 1)
                eval_basis = "leave-one-negative-control-out"
            else:
                eval_threshold = op_threshold
                eval_basis = "all-negative-controls"
            eval_call = int(n_support >= eval_threshold)
            actual = truth[(sample, pathogen)]
            call_rows.append({
                "sample_id": sample, "pathogen": pathogen,
                "high_confidence_support_reads": n_support,
                "operational_threshold_reads": op_threshold,
                "operational_presence_call": op_call,
                "evaluation_threshold_reads": eval_threshold,
                "evaluation_presence_call": eval_call,
                "evaluation_threshold_basis": eval_basis,
                "ground_truth_presence": actual,
                "operational_call_correct": int(op_call == actual),
                "evaluation_call_correct": int(eval_call == actual),
            })
            pooled_truth.append(actual)
            pooled_cv_pred.append(eval_call)
            eval_by_pathogen[pathogen][0].append(actual)
            eval_by_pathogen[pathogen][1].append(eval_call)

    # Per-sample role counts, to document host/background and non-target handling.
    for sample in SAMPLES:
        sample_metrics_rows.append({
            "sample_id": sample,
            "total_reads": len(fastq_lengths[sample]),
            "primary_assigned_reads": sum(1 for r in read_rows if r["sample_id"] == sample and r["role"] != "unmapped"),
            "unmapped_reads": role_counts[sample]["unmapped"],
            "host_primary_reads": role_counts[sample]["host_background"],
            "commensal_primary_reads": role_counts[sample]["commensal_near_neighbour"],
            "contaminant_primary_reads": role_counts[sample]["simulated_reagent_contaminant"],
            "target_pathogen_primary_reads": role_counts[sample]["target_pathogen"],
            "high_confidence_target_read_total": sum(high_target_counts[sample].values()),
        })

    print("[4/5] Evaluating with leave-one-negative-control-out calls")
    eval_rows = []
    for pathogen in PATHOGENS:
        vals = metric_values(*eval_by_pathogen[pathogen])
        eval_rows.append({"scope": pathogen, **vals})
    pooled_metrics = metric_values(pooled_truth, pooled_cv_pred)
    eval_rows.append({"scope": "POOLED_21_DECISIONS", **pooled_metrics})

    # Also report operational (all-negative-control-calibrated) performance,
    # explicitly distinct from the cross-fitted evaluation.
    operational_truth = [int(r["ground_truth_presence"]) for r in call_rows]
    operational_pred = [int(r["operational_presence_call"]) for r in call_rows]
    eval_rows.append({"scope": "POOLED_OPERATIONAL_CALLS_NOT_CROSSFITTED", **metric_values(operational_truth, operational_pred)})

    write_tsv(outdir / "read_level_assignments.tsv", [
        "sample_id", "read_id", "read_length", "reference_id", "organism", "role",
        "reference_accession", "MAPQ", "AS", "NM", "query_coverage",
        "approx_identity", "high_confidence_alignment", "decision_reason",
    ], read_rows)
    write_tsv(outdir / "sample_pathogen_calls.tsv", list(call_rows[0]), call_rows)
    write_tsv(outdir / "threshold_calibration.tsv", list(threshold_rows[0]), threshold_rows)
    write_tsv(outdir / "sample_mapping_summary.tsv", list(sample_metrics_rows[0]), sample_metrics_rows)
    write_tsv(outdir / "evaluation_metrics.tsv", list(eval_rows[0]), eval_rows)

    # Save a machine-readable configuration and concise run metadata.
    summary = {
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "project": str(project),
        "fastq_directory": str(fastq_dir),
        "reference_index": str(index),
        "reference_map": str(map_path),
        "ground_truth_used_for_detection": False,
        "ground_truth_used_for_evaluation_only": True,
        "alignment_reuse_source": (
            str(args.reuse_alignments_from.resolve())
            if args.reuse_alignments_from is not None
            else "newly_generated"
        ),
        "samples": SAMPLES,
        "pathogens": PATHOGENS,
        "negative_control_samples": CONTROL_SAMPLES,
        "alignment": {
            "mapper": "minimap2",
            "preset": "map-ont",
            "secondary": True,
            "max_secondary": 20,
            "secondary_score_ratio": 0.5,
            "threads": args.threads,
        },
        "read_evidence_filters": {
            "minimum_MAPQ": args.min_mapq,
            "minimum_aligned_query_fraction": args.min_query_coverage,
            "minimum_approximate_identity": args.min_identity,
        },
        "sample_call_rule": "high-confidence pathogen read count >= max(minimum_support, maximum negative-control count + 1)",
        "minimum_independent_read_support": args.min_support,
        "operational_thresholds": operational_threshold,
        "cross_fitted_negative_control_evaluation": "Each negative control is evaluated using a threshold calibrated from the other three negative controls; infection samples use all four negative controls.",
        "pooled_cross_fitted_metrics": pooled_metrics,
        "read_counts_by_sample": {s: len(fastq_lengths[s]) for s in SAMPLES},
        "high_confidence_pathogen_reads_by_sample": {
            s: {p: high_target_counts[s][p] for p in PATHOGENS} for s in SAMPLES
        },
    }
    with (outdir / "run_summary.json").open("w") as handle:
        json.dump(summary, handle, indent=2)

    print("[5/5] Complete")
    print(f"Results: {outdir}")
    print("\nSample-level operational calls:")
    for row in call_rows:
        print(
            f"  {row['sample_id']} | {row['pathogen']}: "
            f"{'PRESENT' if row['operational_presence_call'] else 'ABSENT'} "
            f"({row['high_confidence_support_reads']} reads; threshold {row['operational_threshold_reads']})"
        )
    print("\nCross-fitted pooled metrics:")
    for key, value in pooled_metrics.items():
        print(f"  {key}: {value}")
    print("\nImportant: this is a seven-sample synthetic benchmark, not clinical validation.")
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (OSError, ValueError, RuntimeError, subprocess.CalledProcessError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        raise SystemExit(1)
