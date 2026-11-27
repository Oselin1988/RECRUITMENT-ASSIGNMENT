#!/usr/bin/env python3
"""Read-only verification of the final parallel ONT report against VM outputs."""
from __future__ import annotations
import csv, hashlib, json, math, re, subprocess, sys
from collections import Counter, defaultdict
from pathlib import Path

PROJECT = Path(sys.argv[1] if len(sys.argv) > 1 else ".").resolve()
TRIAL = PROJECT / "parallel_regeneration_trial_02"
RESULTS = TRIAL / "detector/step2_results_reused_bams"
PASS = 0
FAIL = 0
WARN = 0


def check(name: str, ok: bool, detail: str = "") -> None:
    global PASS, FAIL
    mark = "PASS" if ok else "FAIL"
    PASS += int(ok)
    FAIL += int(not ok)
    print(f"[{mark}] {name}" + (f" — {detail}" if detail else ""))


def warn(name: str, detail: str) -> None:
    global WARN
    WARN += 1
    print(f"[REVIEW] {name} — {detail}")


def read_tsv(path: Path):
    with path.open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def sha(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def load_json(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def parse_metrics(path: Path):
    out = {}
    for line in path.read_text().splitlines():
        fields = line.split(None, 1)
        if len(fields) == 2:
            out[fields[0]] = fields[1]
    return out


print("=" * 76)
print("FINAL REPORT CLAIM AUDIT — PARALLEL ONT DATASET")
print("Project:", PROJECT)
print("Trial:  ", TRIAL)
print("=" * 76)

# 1. Runtime and parallel execution provenance
metrics_path = TRIAL / "simulation/run_metrics.txt"
manifest_path = TRIAL / "simulation/parallel_execution_manifest.json"
if metrics_path.is_file():
    m = parse_metrics(metrics_path)
    runtime = float(m.get("wall_clock_total_seconds", "nan"))
    check("Complete regeneration runtime <= 600 s", math.isfinite(runtime) and runtime <= 600,
          f"wall_clock_total_seconds={runtime}; minutes={runtime/60:.2f}" if math.isfinite(runtime) else "missing wall-clock metric")
    check("Simulator runtime recorded", "runtime_seconds" in m,
          f"runtime_seconds={m.get('runtime_seconds', 'MISSING')} s")
    check("Runtime scope includes full wrapper", "wall_clock_scope" in m,
          m.get("wall_clock_scope", "scope not recorded"))
else:
    check("Runtime record exists", False, str(metrics_path))

if manifest_path.is_file():
    man = load_json(manifest_path)
    jobs = man.get("jobs", [])
    split = man.get("component_split", {})
    kleb_jobs = [j for j in jobs if j.get("sample_id") == "S03" and j.get("component") == "Klebsiella_pneumoniae"]
    depths = [float(j.get("subrun_depth_x", 0)) for j in kleb_jobs]
    seeds = [int(j.get("seed")) for j in kleb_jobs]
    check("Parallel worker count is four", man.get("worker_count") == 4, str(man.get("worker_count")))
    check("Seven samples in execution manifest", man.get("sample_count") == 7, str(man.get("sample_count")))
    check("25 Badread jobs recorded", len(jobs) == 25, str(len(jobs)))
    check("S03 split into four 2.5x jobs", len(kleb_jobs) == 4 and all(x == 2.5 for x in depths), str(depths))
    check("S03 aggregate requested depth is 10x", abs(sum(depths) - 10.0) < 1e-9, str(sum(depths)))
    check("S03 sub-run seeds recorded", seeds == [21281146, 22281149, 23281152, 24281155], str(seeds))
    bp = man.get("badread_parameters", {})
    check("Badread stress-test settings recorded in manifest", bp.get("length") == [3500, 1800] and bp.get("identity") == "92,99,3" and bp.get("error_model") == "nanopore2023" and bp.get("qscore_model") == "nanopore2023" and float(bp.get("junk_reads_percent", -1)) == 1.0 and float(bp.get("random_reads_percent", -1)) == 1.0 and float(bp.get("chimeras_percent", -1)) == 1.0, "length, identity, error/Q-score models and 1% junk/random/chimera settings")
    sim_path = PROJECT / "simulation/simulate_dataset.py"
    wrapper_path = PROJECT / "simulate_dataset_parallel.py"
    if sim_path.is_file():
        check("Original simulator hash matches manifest", sha(sim_path) == man.get("original_simulator_sha256"), sha(sim_path))
    else:
        check("Original simulator source exists", False, str(sim_path))
    if wrapper_path.is_file():
        check("Parallel wrapper hash matches manifest", sha(wrapper_path) == man.get("parallel_wrapper_sha256"), sha(wrapper_path))
    else:
        warn("Parallel wrapper source", f"not found at {wrapper_path}; manifest still records its hash")
else:
    check("Parallel execution manifest exists", False, str(manifest_path))

# Verify the declared simulation parameters against the generated parameter file.
params_path = TRIAL / "simulation/simulation_parameters.json"
if params_path.is_file():
    sp = load_json(params_path)
    param_ok = (
        sp.get("seed") == 20261126
        and sp.get("sample_count") == 7
        and sp.get("error_model") == "nanopore2023"
        and sp.get("qscore_model") == "nanopore2023"
        and str(sp.get("identity_distribution_mean_max_sd")) == "92,99,3"
        and sp.get("read_length_input_mean_sd_bp") == [3500, 1800]
        and sp.get("retained_read_length_range_bp") == [500, 10000]
        and float(sp.get("commensal_depth_x", -1)) == 0.05
        and float(sp.get("contaminant_depth_x", -1)) == 0.005
        and float(sp.get("host_panel_depth_x", -1)) == 1.0
        and sp.get("host_panel_windows") == 100
        and sp.get("host_panel_total_bp") == 25000000
    )
    check("Simulation parameters match report design", param_ok)
else:
    check("Simulation parameters JSON exists", False)

# Check the three corrected reference-panel assets by their recorded hashes.
ref_dir = PROJECT / "detector/reference_panel"
expected_ref_hashes = {
    "combined reference FASTA": "05f813e0424fa7412effd0339b2ceecbc6316f959695aa3ac94a1dbc1bccef2d",
    "minimap2 reference index": "865a95efc95dd738abc4748e95457380ea6046575c8d8eeb567eacdca12d9a23",
    "reference ID map": "0c79138d33f40abd4b2a091e9aefbdd135b0c30f9f65752d4086276dde79b84f",
}
if ref_dir.is_dir():
    ref_files = [x for x in ref_dir.rglob("*") if x.is_file()]
    for label, expected_hash in expected_ref_hashes.items():
        matches = [x for x in ref_files if sha(x) == expected_hash]
        check(f"Corrected reference panel {label} hash", bool(matches), str(matches[0] if matches else "expected hash not found"))
else:
    warn("Corrected reference panel hashes", f"reference panel directory not found: {ref_dir}")

# 2. FASTQ read-level integrity and sample summaries
try:
    from Bio import SeqIO
    samples = [f"S{i:02d}" for i in range(1, 8)]
    fastq_dir = TRIAL / "fastq"
    fastq_stats = {}
    id_ok = True
    length_ok = True
    for sid in samples:
        fp = fastq_dir / f"{sid}.fastq"
        if not fp.is_file():
            check(f"{sid} FASTQ exists", False, str(fp))
            continue
        count = bases = 0
        min_len = 10**12
        max_len = 0
        seen = set()
        dup = 0
        wrong_prefix = 0
        for rec in SeqIO.parse(str(fp), "fastq"):
            n = len(rec.seq)
            count += 1
            bases += n
            min_len = min(min_len, n)
            max_len = max(max_len, n)
            if not 500 <= n <= 10000:
                length_ok = False
            if rec.id in seen:
                dup += 1
            seen.add(rec.id)
            if not rec.id.startswith(sid + "_read_"):
                wrong_prefix += 1
        id_ok &= dup == 0 and wrong_prefix == 0
        fastq_stats[sid] = (count, bases, min_len, max_len)
        check(f"{sid} FASTQ read length range", count > 0 and min_len >= 500 and max_len <= 10000,
              f"reads={count}; bases={bases}; min={min_len}; max={max_len}")
    check("All FASTQ identifiers unique and sample-prefixed", id_ok)
    check("All seven FASTQs present", len(fastq_stats) == 7, f"{len(fastq_stats)}/7")
    check("Total regenerated reads equal 59,778", sum(x[0] for x in fastq_stats.values()) == 59778,
          str(sum(x[0] for x in fastq_stats.values())))
except Exception as e:
    check("FASTQ validation executed", False, repr(e))

sample_summary_path = TRIAL / "simulation/sample_fastq_summary.tsv"
component_path = TRIAL / "simulation/component_yields.tsv"
if sample_summary_path.is_file() and component_path.is_file() and 'fastq_stats' in locals():
    ss = read_tsv(sample_summary_path)
    comp = read_tsv(component_path)
    sums = defaultdict(lambda: [0, 0])
    for r in comp:
        sums[r["sample_id"]][0] += int(r["reads_after_length_filter"])
        sums[r["sample_id"]][1] += int(r["bases_after_length_filter"])
    comp_match = True
    for r in ss:
        sid = r["sample_id"]
        expected = (int(r["read_count"]), int(r["retained_bases"]))
        observed = tuple(sums[sid])
        q = fastq_stats.get(sid)
        comp_match &= expected == observed and q is not None and expected == q[:2]
    check("Component, sample-summary and FASTQ totals reconcile", comp_match)
    check("21 component-yield rows", len(comp) == 21, str(len(comp)))
else:
    check("Sample/component summary files exist", False)

# 3. Ground truth, contamination, host windows and checksums
gt_path = TRIAL / "ground_truth/ground_truth.tsv"
cont_path = TRIAL / "ground_truth/contamination_schedule.tsv"
if gt_path.is_file():
    gt = read_tsv(gt_path)
    check("Ground truth has 42 data rows", len(gt) == 42, str(len(gt)))
    pathogen_names = {"Staphylococcus aureus", "Pseudomonas aeruginosa", "Klebsiella pneumoniae"}
    target_rows = [r for r in gt if r.get("organism") in pathogen_names]
    target_keys = {(r["sample_id"], r["organism"]) for r in target_rows}
    check("Ground truth has all 21 sample-pathogen records", len(target_rows) == 21 and len(target_keys) == 21, str(len(target_rows)))
else:
    check("Regenerated ground truth exists", False)
if cont_path.is_file():
    cr = read_tsv(cont_path)
    check("Contamination schedule has seven data rows", len(cr) == 7, str(len(cr)))
else:
    check("Contamination schedule exists", False)

host_fasta = TRIAL / "simulation/human_host_windows.fna"
orig_host_fasta = PROJECT / "simulation/human_host_windows.fna"
if host_fasta.is_file():
    try:
        host_records = list(SeqIO.parse(str(host_fasta), "fasta"))
        check("Host panel has 100 x 250-kb records", len(host_records) == 100 and all(len(x.seq) == 250000 for x in host_records),
              f"records={len(host_records)}; total_bp={sum(len(x.seq) for x in host_records):,}")
    except Exception as e:
        check("Host FASTA parses", False, repr(e))
    if orig_host_fasta.is_file():
        check("Parallel host FASTA byte-identical to corrected original", sha(host_fasta) == sha(orig_host_fasta), sha(host_fasta))
else:
    check("Parallel host FASTA exists", False)

manifest_host = TRIAL / "simulation/human_window_manifest.tsv"
orig_manifest_host = PROJECT / "simulation/human_window_manifest.tsv"
if manifest_host.is_file() and orig_manifest_host.is_file():
    check("Human-window manifest byte-identical to corrected original", sha(manifest_host) == sha(orig_manifest_host), sha(manifest_host))
else:
    check("Both human-window manifests exist", False)

if manifest_host.is_file():
    try:
        wr = read_tsv(manifest_host)
        fields = list(wr[0]) if wr else []
        chrom_col = next((x for x in fields if "chrom" in x.lower()), None)
        start_col = next((x for x in fields if "start" in x.lower()), None)
        end_col = next((x for x in fields if "end" in x.lower()), None)
        if chrom_col and start_col and end_col:
            chroms = {r[chrom_col] for r in wr}
            intervals = defaultdict(list)
            for r in wr:
                intervals[r[chrom_col]].append((int(r[start_col]), int(r[end_col])))
            nonoverlap = True
            for chrom, spans in intervals.items():
                spans.sort()
                if any(spans[i][1] >= spans[i+1][0] for i in range(len(spans)-1)):
                    nonoverlap = False
            check("Realised host windows cover 21 chromosomes", len(chroms) == 21, str(len(chroms)))
            check("Host windows are non-overlapping within chromosomes", nonoverlap)
        else:
            warn("Host-window chromosome/overlap audit", f"could not identify chromosome/start/end columns among {fields}")
    except Exception as e:
        warn("Host-window chromosome/overlap audit", repr(e))

# Verify the combined reference FASTA and panel component count by its hash.
if ref_dir.is_dir():
    fasta_matches = [x for x in ref_dir.rglob("*") if x.is_file() and sha(x) == expected_ref_hashes["combined reference FASTA"]]
    if fasta_matches:
        try:
            ref_records = list(SeqIO.parse(str(fasta_matches[0]), "fasta"))
            check("Combined corrected reference panel has 105 FASTA records", len(ref_records) == 105, str(len(ref_records)))
        except Exception as e:
            check("Combined corrected reference FASTA parses", False, repr(e))

# verify listed output checksums from project root
checksum_file = TRIAL / "simulation/OUTPUT_SHA256SUMS"
if checksum_file.is_file():
    proc = subprocess.run(["sha256sum", "-c", str(checksum_file)], cwd=PROJECT, text=True, capture_output=True)
    check("Output checksum manifest verifies", proc.returncode == 0,
          f"sha256sum exit={proc.returncode}; checked lines={sum(1 for x in proc.stdout.splitlines() if x.endswith(': OK'))}")
    if proc.returncode != 0:
        print(proc.stdout)
        print(proc.stderr)
else:
    check("Output checksum manifest exists", False)

# 4. Truth adapter equivalence
adapter = TRIAL / "ground_truth/detector_truth_adapter.tsv"
old_truth = PROJECT / "step1_corrected_truth/ground_truth.tsv"
if adapter.is_file() and old_truth.is_file() and gt_path.is_file():
    ar = read_tsv(adapter)
    oldr = read_tsv(old_truth)
    newmap = {(r["sample_id"], r["organism"]): r["present_at_sequencing"] for r in gt if r.get("organism") in pathogen_names}
    amap = {(r["sample_id"], r["organism"]): r["present"] for r in ar}
    oldmap = {(r["sample_id"], r["organism"]): r["present"] for r in oldr if r.get("organism") in pathogen_names}
    keys = {(f"S{i:02d}", p) for i in range(1,8) for p in pathogen_names}
    match = set(newmap) == keys and set(amap) == keys and set(oldmap) == keys and all(newmap[k] == amap[k] == oldmap[k] for k in keys)
    check("21 adapter labels match present_at_sequencing and corrected truth", match,
          f"adapter={len(ar)}; old target labels={len(oldmap)}")
else:
    warn("Ground-truth adapter equivalence", "adapter or original corrected truth file not found at expected path")

# 5. Detector configuration and evaluation
summary_path = RESULTS / "run_summary.json"
calls_path = RESULTS / "sample_pathogen_calls.tsv"
metrics_path = RESULTS / "evaluation_metrics.tsv"
threshold_path = RESULTS / "threshold_calibration.tsv"
read_path = RESULTS / "read_level_assignments.tsv"
if summary_path.is_file():
    ds = load_json(summary_path)
    filt = ds.get("read_evidence_filters", {})
    aln = ds.get("alignment", {})
    check("Detector summary points to regenerated FASTQ directory", Path(ds.get("fastq_directory", "")).resolve() == (TRIAL/"fastq").resolve(), ds.get("fastq_directory", ""))
    check("Ground truth not used for detection", ds.get("ground_truth_used_for_detection") is False)
    check("Ground truth used for evaluation only", ds.get("ground_truth_used_for_evaluation_only") is True)
    check("Detector alignment config matches report", aln.get("mapper") == "minimap2" and aln.get("preset") == "map-ont" and aln.get("secondary") is True and aln.get("max_secondary") == 20 and float(aln.get("secondary_score_ratio", -1)) == 0.5 and aln.get("threads") == 4)
    check("Detector evidence filters match report", int(filt.get("minimum_MAPQ", -1)) == 20 and float(filt.get("minimum_aligned_query_fraction", -1)) == 0.5 and float(filt.get("minimum_approximate_identity", -1)) == 0.75)
    check("Minimum support equals two reads", ds.get("minimum_independent_read_support") == 2)
    check("Detector reused the completed trial BAMs", Path(ds.get("alignment_reuse_source", "")).resolve() == (RESULTS.parent/"step2_results/alignments").resolve(), ds.get("alignment_reuse_source", ""))
else:
    check("Detector run summary exists", False)

if RESULTS.exists():
    bam_dir = TRIAL / "detector/step2_results/alignments"
    bam_ok = all((bam_dir/f"S{i:02d}.bam").is_file() and (bam_dir/f"S{i:02d}.bam").stat().st_size > 0 for i in range(1,8))
    check("Seven completed BAM alignments exist", bam_ok)

if calls_path.is_file():
    calls = read_tsv(calls_path)
    check("Exactly 21 sample-pathogen calls", len(calls) == 21, str(len(calls)))
    tp=fp=tn=fn=0
    for r in calls:
        truth = int(r["ground_truth_presence"])
        pred = int(r["evaluation_presence_call"])
        if truth and pred: tp += 1
        elif not truth and pred: fp += 1
        elif not truth and not pred: tn += 1
        else: fn += 1
    check("Regenerated call confusion counts are 3/0/18/0", (tp,fp,tn,fn)==(3,0,18,0), f"TP={tp}; FP={fp}; TN={tn}; FN={fn}")
else:
    check("Sample-pathogen calls file exists", False)

if metrics_path.is_file():
    mets = read_tsv(metrics_path)
    pooled = next((r for r in mets if r.get("scope") == "POOLED_21_DECISIONS"), None)
    ok = bool(pooled) and int(pooled["n"]) == 21 and [int(pooled[k]) for k in ("TP","FP","TN","FN")] == [3,0,18,0]
    if ok:
        ok &= all(abs(float(pooled[k])-1.0)<1e-12 for k in ("sensitivity","specificity","precision_PPV","NPV","F1","accuracy","balanced_accuracy","MCC"))
    check("Pooled metrics file supports report values", ok, "pooled row present; all eight point metrics = 1.0" if ok else "pooled row or metrics differ")
    expected_pathogens = {"Klebsiella pneumoniae", "Pseudomonas aeruginosa", "Staphylococcus aureus"}
    per_pathogen = {r.get("scope"): r for r in mets if r.get("scope") in expected_pathogens}
    per_ok = set(per_pathogen) == expected_pathogens and all(
        int(per_pathogen[k]["n"]) == 7
        and [int(per_pathogen[k][x]) for x in ("TP","FP","TN","FN")] == [1,0,6,0]
        and all(abs(float(per_pathogen[k][x])-1.0)<1e-12 for x in ("sensitivity","specificity","precision_PPV","NPV","F1","accuracy","balanced_accuracy","MCC"))
        for k in expected_pathogens
    )
    check("Per-pathogen metrics support report table", per_ok)
    try:
        from scipy.stats import beta
        ci = {
            "3/3": (float(beta.ppf(0.025, 3, 1)), 1.0),
            "18/18": (float(beta.ppf(0.025, 18, 1)), 1.0),
            "1/1": (float(beta.ppf(0.025, 1, 1)), 1.0),
            "6/6": (float(beta.ppf(0.025, 6, 1)), 1.0),
        }
        ci_ok = (round(ci["3/3"][0]*100,1) == 29.2 and round(ci["18/18"][0]*100,1) == 81.5 and round(ci["1/1"][0]*100,1) == 2.5 and round(ci["6/6"][0]*100,1) == 54.1)
        check("Reported exact two-sided Clopper-Pearson interval lower bounds", ci_ok,
              "; ".join(f"{k}: {v[0]*100:.1f}–100%" for k,v in ci.items()))
    except Exception as e:
        warn("Clopper-Pearson interval recalculation", f"SciPy unavailable or calculation failed: {e}")
else:
    check("Evaluation metrics file exists", False)

if threshold_path.is_file():
    th = read_tsv(threshold_path)
    ok = len(th) == 3 and all(r.get("negative_controls") == "S04,S05,S06,S07" and int(r["maximum_negative_control_count"]) == 0 and int(r["operational_threshold_reads"]) == 2 for r in th)
    check("Three pathogen thresholds calibrated from four negative controls", ok)
else:
    check("Threshold calibration file exists", False)

if read_path.is_file():
    rr = read_tsv(read_path)
    check("Read-level assignment rows equal 59,778", len(rr) == 59778, str(len(rr)))
    specs = {
        ("S01","Staphylococcus aureus"): (9,9,Counter()),
        ("S02","Pseudomonas aeruginosa"): (1743,1709,Counter({"low_MAPQ":4})),
        ("S03","Klebsiella pneumoniae"): (15035,14727,Counter({"low_MAPQ":22,"low_query_coverage":6})),
    }
    # Compare the report's generated and primary/high-confidence counts and rejection reasons.
    comp = read_tsv(component_path)
    comp_lookup = {(x["sample_id"], x["component"]): int(x["reads_after_length_filter"]) for x in comp}
    audit_ok = True
    for (sid, organism), (gen_expected, primary_expected, reason_expected) in specs.items():
        assigned = [x for x in rr if x["sample_id"] == sid and x.get("organism") == organism]
        high = [x for x in assigned if str(x.get("high_confidence_alignment", "")).lower() in {"true","1","yes"}]
        rejected = [x for x in assigned if x not in high]
        reasons = Counter(x.get("decision_reason", "") for x in rejected)
        generated = comp_lookup.get((sid, organism.replace(" ","_")), -1)
        expected_high = {("S01","Staphylococcus aureus"):9,("S02","Pseudomonas aeruginosa"):1705,("S03","Klebsiella pneumoniae"):14699}[(sid,organism)]
        good = generated == gen_expected and len(assigned) == primary_expected and len(high) == expected_high and reasons == reason_expected
        audit_ok &= good
        print(f"[{'PASS' if good else 'FAIL'}] {sid} {organism} read-level counts — generated={generated}; primary={len(assigned)}; high-confidence={len(high)}; rejects={dict(reasons)}")
    check("All target read-retention claims match read-level evidence", audit_ok)
else:
    check("Read-level assignment file exists", False)

# 6. Software versions and report file presence
for command, label in ((["badread","--version"], "Badread version"), (["minimap2","--version"], "minimap2 version")):
    try:
        p = subprocess.run(command, text=True, capture_output=True, timeout=15)
        out = (p.stdout or p.stderr).strip().splitlines()
        print(f"[INFO] {label}: {out[0] if out else 'no version text'}")
    except Exception as e:
        warn(label, str(e))

# Exact version assertions made in the report.
try:
    badread_v = subprocess.run(["badread", "--version"], text=True, capture_output=True, timeout=15)
    badread_text = (badread_v.stdout + badread_v.stderr).strip()
    check("Badread version is 0.4.2", "0.4.2" in badread_text, badread_text)
except Exception as e:
    warn("Badread version assertion", str(e))
try:
    mm_v = subprocess.run(["minimap2", "--version"], text=True, capture_output=True, timeout=15)
    mm_text = (mm_v.stdout + mm_v.stderr).strip()
    check("minimap2 version is 2.31-r1302", "2.31-r1302" in mm_text, mm_text)
except Exception as e:
    warn("minimap2 version assertion", str(e))

report = PROJECT / "docs/FINAL_REPORT.md"
if report.is_file():
    rt = report.read_text(errors="replace")
    check("Final report file exists in project docs", True, str(report))
    check("Report contains final parallel runtime", "570.96" in rt and "9.52" in rt)
    check("Report contains regenerated S03 target counts", "15,035" in rt and "14,727" in rt and "14,699" in rt)
    check("Report contains final confusion matrix", all(x in rt for x in ("three true positives", "zero false positives", "18 true negatives", "zero false negatives")))
else:
    warn("Report file", "docs/FINAL_REPORT.md not found; upload/copy the report into this project to verify its wording")

print("\n" + "=" * 76)
print(f"AUDIT SUMMARY: {PASS} PASS | {FAIL} FAIL | {WARN} REVIEW")
print("A PASS verifies the stated claim against the files currently present in this VM.")
print("REVIEW items require human/source-document judgement and are not automatic failures.")
print("=" * 76)
sys.exit(1 if FAIL else 0)
