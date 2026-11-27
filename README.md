# ONT Recruitment Assignment

This repository contains the concise assignment submission and supporting reproducibility documentation for the synthetic ONT taxonomic-classification benchmark.

## Submission files

- `submission/ASSIGNMENT_SUBMISSION_REPORT.docx` — formatted report for submission (main text follows the assignment's five required sections and two-page limit, excluding figure/references).
- `submission/ASSIGNMENT_SUBMISSION_REPORT.md` — Markdown version of the same report.
- `submission/assignment_results_figure.png` — Figure 1 used by the report.

## Supporting documentation

- `docs/FINAL_REPORT_PARALLEL_ANALYSIS.md` — extended technical report describing the parallel regeneration/independent-seed analysis, methods, results and limitations.
- `scripts/audit_final_report.py` — VM-side verification script for checking report claims against the project outputs.
- `scripts/create_assignment_report.py` — source script used to build the formatted assignment report.

## Data and reproducibility note

The large synthetic FASTQ, BAM and minimap2 index files are intentionally not included in this repository. They remain in the working VM project directory. The audit script expects the project layout and outputs described in the extended report; run it from the project root with the project path as its argument.

The benchmark is synthetic and does not constitute clinical validation. The reported 100% point metrics apply only to the seven-sample synthetic holdout described in the report.
