# Parallel ONT taxonomic classification benchmark

**Assignment report** | Independent-seed dataset | 27 November 2026

## 1. Simulation design

We modelled seven synthetic metagenomic samples: S01 contained *Staphylococcus aureus* (10 copies/mL; nominal 0.01×), S02 *Pseudomonas aeruginosa* (1,000 copies/mL; 1×), and S03 *Klebsiella pneumoniae* (10,000 copies/mL; 10×); S04–S06 were healthy-donor negatives and S07 an extraction blank. The hard case was low-load S01, where only a small number of target reads had to be distinguished from host, commensal and contaminant background.

The six plasma-like samples contained a human GRCh38.p14-derived 25-Mb host panel (1×; 100 non-overlapping 250-kb windows) and *Staphylococcus epidermidis* (0.05×). *Methylorubrum extorquens* AM1 chromosome NC_012808.1 was included at 0.005× in all seven samples, including the blank. The host panel was a subset of the human genome; AM1 plasmids were documented but not simulated because copy-number assumptions were unavailable.

Badread v0.4.2 [1] used the nanopore2023 error and Q-score models, identity distribution 92/99/3 (mean/maximum/SD), and gamma-distributed fragment lengths with mean/SD 3,500/1,800 bp; reads outside 500–10,000 bp were discarded. Junk, random and chimera rates were each configured at 1%; adapter and glitch behaviour followed Badread settings. The 92% mean identity was a deliberately degraded stress-test setting. Copies/mL-to-depth conversion (copies/mL × 0.001) was an arbitrary simulation calibration, not a physical plasma-to-coverage model.

## 2. Method

We used rule-based competitive reference mapping rather than a trained classifier. Minimap2 v2.31-r1302 [2] (`map-ont`) mapped reads against a combined panel of the three pathogens, host windows, *S. epidermidis* and AM1 [3]. Secondary alignments were emitted (maximum 20; score ratio 0.5), but detector attribution used primary alignments only. A primary target assignment was high-confidence at MAPQ ≥20, aligned query fraction ≥0.50 and approximate identity ≥0.75. Query fraction was aligned query bases/read length (capped at 1); identity was approximated from CIGAR/NM information.

A pathogen was called present when high-confidence support was at least max(2, maximum corresponding negative-control support + 1). Four negative controls (S04–S07) were used for calibration; in cross-fitted evaluation, each negative control was assessed using the other three, while positive samples used all four. Ground truth was loaded only after mapping, filtering and calls, for evaluation only. As this was a threshold rule rather than model training, class weighting and resampling were not applicable. Long-read error was addressed through the Badread stress-test model, competitive mapping and alignment-quality filters. MAPQ 20 was explicitly supplied; its original selection rationale was not documented.

For regeneration, 25 independent Badread jobs ran with four concurrent workers. S03 *K. pneumoniae* was split into four deterministic 2.5× sub-runs (aggregate requested depth 10×); other components retained their original component seeds. The parallel run used independent seed 20261126 and preserved the human host-window FASTA and manifest exactly. Split-run reads are not byte-identical to a single 10× run.

## 3. Results

Complete regeneration, including validation, metadata and checksums, took 570.96 seconds (9.52 min), meeting the ≤600-s requirement by 29.04 s. Seven FASTQs contained 59,778 reads; all reads were 500–10,000 bp, identifiers were unique, component counts reconciled with sample totals, and all 20 checksum entries passed. The 100-window (25-Mb) host FASTA and window manifest were byte-identical to the corrected original holdout panel.

All 21 sample–pathogen decisions agreed with ground truth: three true positives, zero false positives, 18 true negatives and zero false negatives (TP=3, FP=0, TN=18, FN=0). Sensitivity, specificity, PPV, NPV, F1, accuracy, balanced accuracy and MCC were each 1.00. Per pathogen, each had 1/1 positive and 6/6 negative decisions. The pooled exact two-sided 95% Clopper–Pearson intervals were 29.2–100% for sensitivity and PPV (3/3), and 81.5–100% for specificity and NPV (18/18). These are descriptive decision-level intervals: negative decisions share the same underlying samples and are not 18 independent biological specimens.

Generated / primary-assigned / high-confidence target reads were S01: 9/9/9; S02: 1,743/1,709/1,705; and S03: 15,035/14,727/14,699 (97.77% high-confidence retention for S03). Figure 1 summarises classification estimates and target-read retention.

## Figure 1

![Figure 1: Classification performance and target-read retention](assignment_results_figure.png)

**Figure 1.** Panel A shows observed sample–pathogen classification proportions with exact two-sided 95% Clopper–Pearson intervals (descriptive decision-level intervals); panel B shows high-confidence target-read retention among generated target-component reads. The pooled negative-decision intervals are not adjusted for dependence among decisions from the same sample.

## 4. Error analysis & self-critique

No sample-level false positives or false negatives occurred. At read level, 34 S02 and 308 S03 generated target-component reads did not become primary assignments to their expected targets; the available aggregate summaries do not establish their alternative destinations, so they cannot be attributed specifically to host, commensal, contaminant or unmapped categories. Of primary target assignments rejected by the confidence filters, S02 had four low-MAPQ reads; S03 had 22 low-MAPQ and six low-query-coverage reads. S01 retained all nine generated target reads, but this single simulated instance does not establish a limit of detection.

Likely artefact-sensitive features include the fixed Badread error model, selected read-length distribution, single reference strain per pathogen, simplified 25-Mb host panel, and deliberate AM1 chromosome-only contamination. Different pathogen loads prevent separation of organism effects from load effects. The copies/mL calibration is non-physical. Only one positive sample per pathogen was tested; no clinical samples or alternative error models were evaluated. Perfect benchmark metrics therefore do not imply clinical diagnostic accuracy or generalisation.

## 5. Next steps

1. **10× more data:** generate independent sample-level replicates across multiple strains and a broader, matched pathogen-load series; vary host backgrounds, commensals and negative-control contamination. This would help separate organism-specific effects from load effects and provide more informative estimates of detection probability.

2. **10× more compute:** expand stress testing across alternative ONT error/Q-score models, identity and read-length distributions, chimera rates, related-species references and contaminant backgrounds. Re-evaluate the frozen detector on these conditions and, where suitable independent data are available, assess transfer beyond the synthetic benchmark.

## Reproducibility package and ground truth

The complete fixed-seed simulation source is supplied with this report.
The parallel execution wrapper is `reproducibility/source/simulate_dataset_parallel.py`,
and the underlying seven-sample simulator is
`reproducibility/source/simulation/simulate_dataset.py`. The sample-level
ground-truth table is supplied as `submission/ground_truth.tsv` (42 data rows).

The simulation uses fixed seed **20261126** and four concurrent Badread
workers. The submitted regeneration entry point is
`reproducibility/regenerate.sh`. It creates a new output directory, runs
the parallel simulator, and checks the regenerated ground truth
byte-for-byte against the submitted TSV. It enforces a 600-second
runtime limit.

The recorded parallel regeneration completed in **570.96 seconds
(9.52 minutes)**, including validation, metadata generation and checksums.
The recorded environment used Badread 0.4.2 and samtools 1.25.
Reference FASTA files are identified in `references/README.md`; large
reference files are supplied locally rather than committed to GitHub.

## References

1. Wick RR, Judd LM, Holt KE. Badread: simulation of errors in long-read sequencing. *J Open Source Softw.* 2019;4(36):1316. doi:10.21105/joss.01316.
2. Li H. Minimap2: pairwise alignment for nucleotide sequences. *Bioinformatics.* 2018;34(18):3094–3100. doi:10.1093/bioinformatics/bty191.
3. NCBI RefSeq records used: NC_007793.1, NC_002516.2, NC_009648.1, NC_004461.1, NC_012808.1 and GRCh38.p14 primary chromosomes 1–22 and X.