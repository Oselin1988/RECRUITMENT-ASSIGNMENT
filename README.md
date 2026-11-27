# Simulation-Based Evaluation of Bacterial Read Identification in Human-Background Oxford Nanopore Sequencing Data

This repository contains the assignment submission, final technical report,
detector source code, evaluation outputs and reproducibility documentation
for a synthetic Oxford Nanopore Technologies (ONT) taxonomic-classification
benchmark.

## 1. Main assignment submission

- `submission/ASSIGNMENT_SUBMISSION_REPORT.docx` — formatted assignment report.
- `submission/ASSIGNMENT_SUBMISSION_REPORT.md` — Markdown version.
- `submission/assignment_results_figure.png` — report figure.

## 2. Final report and supporting documentation

- `docs/FINAL_REPORT.md` — authoritative final report for the
  `parallel_regeneration_trial_02` dataset and final evaluation.
- `docs/FINAL_REPORT_PARALLEL_ANALYSIS.md` — supplementary technical report
  describing parallel regeneration, analysis and methodological limitations.
- `docs/final_results/` — saved final evaluation outputs.
- `scripts/audit_final_report.py` — read-only report-claim audit.
- `scripts/create_assignment_report.py` — assignment report generation source.

## 3. Detector source code

The detector is rule-based and uses competitive minimap2 alignment. It is
not a trained machine-learning classifier.

- `detector/build_reference_panel.py` — reference-panel construction.
- `detector/run_detector.py` — initial competitive mapping and detector run;
  creates BAM alignments under `detector/step2_results/alignments/`.
- `detector/run_detector_reuse_bams.py` — final evaluation wrapper; reuses
  existing BAM files and writes results under
  `detector/step2_results_reused_bams/`.

The final reported evaluation used the second stage with the BAM files
generated during the initial mapping stage. The final outputs are preserved
in `docs/final_results/`.

## 4. Ground-truth adapter

- `ground_truth/detector_truth_adapter.tsv` — detector-compatible truth labels.
- `ground_truth/truth_adapter_provenance.txt` — adapter provenance.

The adapter maps the regenerated simulation truth field
`present_at_sequencing` to the detector's expected `present` field.
The original simulation ground truth was not modified.

Ground truth was used for evaluation only, not for detector calls or
threshold calibration.

## 5. Two-stage detector workflow

The final VM project uses the following layout:

- `fastq/` — seven regenerated sample FASTQ files.
- `detector/reference_panel/` — combined reference index and reference map.
- `step1_corrected_truth/` — corrected evaluation truth.
- `detector/step2_results/alignments/` — BAM files from initial mapping.
- `detector/step2_results_reused_bams/` — final reused-BAM evaluation outputs.

The initial mapping stage uses `detector/run_detector.py`.
The final evaluation stage uses `detector/run_detector_reuse_bams.py`
with `--reuse-alignments-from` pointing to the initial BAM directory.

Both scripts accept a `--project` argument identifying the project directory.
The final evaluation uses minimap2 `map-ont`, MAPQ >= 20, aligned query
coverage >= 0.50, approximate identity >= 0.75 and minimum independent
read support of two.

The reference builder's exact options are available with:

    python detector/build_reference_panel.py --help

The final reused-BAM evaluation can be run with:

    python detector/run_detector_reuse_bams.py \
      --project /path/to/parallel_regeneration_trial_02 \
      --reuse-alignments-from /path/to/parallel_regeneration_trial_02/detector/step2_results/alignments \
      --threads 4 \
      --min-mapq 20 \
      --min-query-coverage 0.50 \
      --min-identity 0.75 \
      --min-support 2

This requires the project inputs, reference index, reference map, FASTQ
files, corrected truth and previously generated BAM files to be present.
The output directory must not already exist unless `--overwrite` is used.

## 6. Data availability and reproducibility

Large generated FASTQ files, BAM files, minimap2 indexes and complete
working datasets are intentionally excluded from this GitHub repository.
They are retained in the working VM project.

The final read-level assignment table and compact evaluation outputs are
included under `docs/final_results/`. The run summary preserves metadata
from the original VM execution, including its original absolute paths.

Reference sequence requirements and placement instructions are documented
in `references/README.md`.

The report audit expects the complete VM project layout, including
`parallel_regeneration_trial_02/`. It cannot be run against this repository
alone. Example:

    python scripts/audit_final_report.py \
      /path/to/independent_holdout_20261126

## 7. Results and limitations

The final regenerated holdout comprised seven samples and 21
sample-by-pathogen decisions: three true positives, zero false positives,
18 true negatives and zero false negatives.

The pooled point metrics were 1.00 in this synthetic benchmark. These
results do not establish clinical diagnostic performance or generalisation
to clinical samples.
