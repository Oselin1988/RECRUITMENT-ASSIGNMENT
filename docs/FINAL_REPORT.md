# ONT-Based Taxonomic Classification Benchmark

## Synthetic simulation design, parallel regeneration, competitive mapping and independent-seed evaluation

**Report date:** 27 November 2026
**Final dataset:** `parallel_regeneration_trial_02`
**Project:** `BioAI_ONT_Assignment/independent_holdout_20261126`

---

## Abstract

This study developed and evaluated a synthetic Oxford Nanopore Technologies (ONT)-style taxonomic classification benchmark comprising seven samples, three target bacterial pathogens, a human-background panel, a commensal near-neighbour and a deliberately introduced reagent contaminant.

The final dataset was regenerated using a four-worker parallel implementation. The high-depth *Klebsiella pneumoniae* component in S03 was divided into four independently seeded Badread sub-runs, each requesting 2.5× depth, for an aggregate requested depth of 10×. Complete regeneration, including FASTQ validation, metadata and checksum generation, took 570.96 seconds (9.52 minutes), meeting the assignment's maximum of 600 seconds.

All seven regenerated FASTQs passed the specified 500–10,000 bp read-length validation. Component read and base totals reconciled with sample summaries; read identifiers were unique; the output checksums verified; and both the human-window manifest and human host-panel FASTA were identical to those of the corrected reference design.

The regenerated reads were evaluated using competitive minimap2 mapping and a fixed-threshold rule-based detector. Evaluation comprised 21 sample-by-pathogen decisions and yielded three true positives, zero false positives, 18 true negatives and zero false negatives. All reported pooled point metrics were 1.00. These findings describe performance in this small synthetic benchmark and do not establish clinical diagnostic performance.

---

## 1. Simulation design

### 1.1 Sample composition

Seven synthetic metagenomic samples were constructed to evaluate long-read taxonomic classification in a host-rich background. Three samples contained one target pathogen each: *Staphylococcus aureus* (S01; 10 copies/mL; simulated relative depth 0.01×), *Pseudomonas aeruginosa* (S02; 1,000 copies/mL; 1×) and *Klebsiella pneumoniae* (S03; 10,000 copies/mL; 10×). Three healthy-donor samples (S04–S06) and one extraction blank (S07) served as negative controls.

The six plasma-like samples (S01–S06) also contained a human host component at 1× and *Staphylococcus epidermidis* as a commensal near-neighbour at 0.05×. *Methylorubrum extorquens* AM1 was introduced as a synthetic reagent contaminant at 0.005× in all seven samples, including the extraction blank.

| Sample | Sample type | Target pathogen | Copies/mL | Requested target depth |
|---|---|---|---:|---:|
| S01 | Confirmed infection | *S. aureus* | 10 | 0.01× |
| S02 | Confirmed infection | *P. aeruginosa* | 1,000 | 1.0× |
| S03 | Confirmed infection | *K. pneumoniae* | 10,000 | 10.0× |
| S04 | Healthy donor | None | 0 | 0× |
| S05 | Healthy donor | None | 0 | 0× |
| S06 | Healthy donor | None | 0 | 0× |
| S07 | Extraction blank | None | 0 | 0× |

### 1.2 Synthetic depth calibration and background design

Pathogen relative depth was set using the explicitly synthetic calibration:

`relative depth (×) = copies/mL × 0.001`

This is an arbitrary, documented simulation calibration, not a physical conversion between plasma concentration and sequencing coverage. The assignment did not provide plasma volume, extraction recovery, library efficiency or sequencing-yield parameters required for such a conversion. These depth values therefore describe the simulation design and must not be interpreted as measured microbial concentrations or clinical sequencing yields.

The human host component consisted of 100 non-overlapping windows of 250,000 bp each, giving a total sampled panel of 25,000,000 bp. Windows were selected from GRCh38.p14 primary chromosomes 1–22 and X. The realised draw represented 21 chromosomes. This was a sampled host panel, not the complete human genome.

All five AM1 replicons were documented in the reference manifest, but only chromosome NC_012808.1 was simulated. Plasmid copy-number assumptions were not introduced because no supporting copy-number data were specified.

### 1.3 Badread settings and stress-test design

Reads were generated with Badread v0.4.2 using its `nanopore2023` error and Q-score models. The configured read-identity distribution had a mean of 92%, maximum of 99% and standard deviation of 3%, representing a deliberately degraded sequencing stress test rather than a measured clinical platform specification. Input fragment lengths used a gamma distribution with a mean of 3,500 bp and standard deviation of 1,800 bp. Reads outside 500–10,000 bp were discarded.

The simulation explicitly set junk-read, random-read and chimera rates to 1% each. Adapter and glitch behaviour used Badread's corresponding default settings. The fixed base seed was 20261126. The low-load S01 sample was the principal hard case: a small *S. aureus* component had to be distinguished from host background, commensal reads and deliberate reagent contamination. S07 was a negative extraction blank containing the deliberately introduced AM1 contamination signal.

---

## 2. Method

### 2.1 Parallel data regeneration

The final dataset was generated by a parallel wrapper that launched 25 independent Badread jobs using four concurrent workers. Independent component jobs were executed concurrently and their retained reads were merged in deterministic sample and component order. The original sample composition, declared component depth targets, Badread error and Q-score models, read-length distribution, identity distribution and retained read-length range were preserved.

The S03 *K. pneumoniae* component, originally requested at 10×, was divided into four independently seeded sub-runs, each requesting 2.5×. Their aggregate requested depth was therefore 10×. The four actual sub-run seeds were:

- 21281146
- 22281149
- 23281152
- 24281155

Unsplit components retained their original component seeds. The exact job definitions, sub-run seeds, worker count and Badread settings are recorded in `parallel_regeneration_trial_02/simulation/parallel_execution_manifest.json`. The aggregated S03 component-yield row records the base component seed; the execution manifest is the authoritative record of the four actual S03 sub-run seeds.

The parallel procedure preserves the declared simulation design and aggregate requested depth, but it does not generate byte-identical random reads to the original single-process S03 10× run. The regenerated FASTQs in `parallel_regeneration_trial_02/` are the sole final analysis dataset reported here.

### 2.2 Regeneration runtime

The original sequential implementation recorded 2,293.40 seconds (38.22 minutes), exceeding the assignment's 600-second limit. The final parallel implementation recorded:

| Runtime measure | Result |
|---|---:|
| Simulator runtime | 570.63 seconds |
| Complete wall-clock runtime | **570.96 seconds** |
| Complete wall-clock runtime | **9.52 minutes** |
| Assignment maximum | 600 seconds (10 minutes) |
| Margin below maximum | **29.04 seconds** |

The complete wall-clock value includes the parallel wrapper through FASTQ validation, metadata generation and checksum writing. The successful run therefore met the requirement that the dataset be regenerable in 10 minutes or less on the tested VM. The measured runtime is specific to the available VM resources and execution conditions; it should not be assumed to apply unchanged to other hardware.

### 2.3 Competitive mapping and detector

A rule-based competitive reference-mapping detector was used; no machine-learning classifier was trained. Minimap2 v2.31-r1302 was run in ONT mapping mode (`map-ont`) against a combined reference panel containing the three target pathogens, human host sequences, the commensal and AM1. The aligner was configured to emit secondary alignments, with a maximum of 20 secondary alignments and a secondary-score ratio of 0.5. Detector attribution used mapped primary alignments only; unmapped, secondary and supplementary records were not treated as primary taxonomic assignments.

A primary target assignment was accepted as high-confidence only if it met all three criteria:

- MAPQ ≥20;
- aligned query fraction ≥0.50;
- approximate sequence identity ≥0.75.

The holdout invocation explicitly supplied these settings and a minimum independent target-support requirement of two reads. The MAPQ threshold was therefore not merely an implicit default. Its original selection rationale remains undocumented.

Aligned query fraction was calculated as aligned query bases divided by read length, capped at 1.0. Approximate identity was derived from CIGAR alignment information and the NM edit-distance tag, accounting for insertions and deletions. These are alignment-derived approximations rather than independent measurements of base-level sequencing accuracy.

A target was called present when its high-confidence read support met the greater of the minimum support of two reads or one more than the maximum corresponding negative-control support. Competitive mapping against host, commensal and contaminant references was followed by negative-control-based threshold calibration. Because no statistical classifier was trained, class weights and resampling were not applicable.

Ground-truth labels were not used to generate detector calls or calibrate detection thresholds. The detector performed mapping, read filtering, support calculation and negative-control calibration before loading ground truth for evaluation. Each negative control was evaluated using a threshold calibrated from the other three negative controls, while positive samples used all four negative controls. No positive-sample outcome was used to select the operational threshold.

### 2.4 Holdout, reference-panel provenance and truth adapter

The holdout simulation used base seed 20261126. The corrected, project-local reference panel was used for the parallel trial. The combined reference FASTA, minimap2 index and reference ID map were retained with recorded SHA-256 hashes in the project audit history. The corrected panel contained the 100 holdout host sequences and the five non-host reference components. The parallel trial's human host FASTA was byte-identical to the original corrected host FASTA.

The original holdout reference-panel path had previously been found to point to a shared parent-project panel rather than the independently generated holdout host windows. This provenance issue was corrected by building and activating a project-local panel. Final detector results reported here use the corrected panel, not the earlier incorrect panel arrangement.

The regenerated simulation ground truth records `present_at_sequencing`; the detector expects a column named `present`. A separate detector-compatible adapter mapped `present_at_sequencing` to `present` for the 21 sample-by-pathogen records. Before evaluation, all 21 adapted labels were compared with the existing corrected evaluation truth: there were zero mismatches and zero missing or invalid labels. The authoritative regenerated ground-truth file was not modified; the adapter and its provenance record were kept separately in the trial.

### 2.5 Alignment reuse and evaluation

Competitive mapping of all seven regenerated FASTQs completed and produced seven BAM files. The subsequent detector/evaluation run reused those completed BAMs with a separate detector wrapper, avoiding a second mapping operation. The BAMs had been generated from the regenerated trial FASTQs using the corrected reference panel and the stated alignment configuration. The reuse source and detector settings are recorded in `parallel_regeneration_trial_02/detector/step2_results_reused_bams/run_summary.json`.

The parent benchmark's earlier MAPQ sensitivity checks at thresholds 10 and 30 belong to the parent dataset. They do not establish MAPQ robustness on this regenerated parallel holdout and are not included as holdout sensitivity results. The present evaluation is a synthetic computational benchmark, not a clinical cohort or a comparison of alternative sequencing-error models.

---

## 3. Held-out results

### 3.1 Regenerated FASTQ quality control

All seven FASTQ files passed independent validation. All retained reads were between 500 and 10,000 bp. Component read and base totals reconciled exactly with sample FASTQ summaries, and sample-specific read identifiers were unique.

| Sample | FASTQ reads | Total bases | Minimum read length | Maximum read length |
|---|---:|---:|---:|---:|
| S01 | 7,111 | 24,777,712 | 508 | 9,990 |
| S02 | 9,010 | 30,744,270 | 500 | 9,980 |
| S03 | 22,274 | 76,985,041 | 500 | 9,997 |
| S04 | 7,121 | 24,785,948 | 501 | 9,994 |
| S05 | 7,123 | 24,783,563 | 500 | 9,996 |
| S06 | 7,131 | 24,788,705 | 506 | 9,997 |
| S07 | 8 | 27,831 | 1,215 | 7,268 |

The independent FASTQ audit found zero invalid read lengths and zero duplicate identifiers across the seven sample files. The read-level detector output contained 59,778 rows, matching the total number of regenerated reads.

### 3.2 Host-panel and output integrity

The regenerated human-window manifest had the same SHA-256 hash as the original corrected manifest:

`c64855d6fbb5367c06a00db861645e2d962fba5a96a7dfd1821bbd5c0494dc7a`

The original and parallel human host-panel FASTA files were also byte-identical:

`1d01ff59c5597f061c888f127f9d6923058c9a26b8522918ae62d07330092e2e`

The panel contained exactly 100 records of 250,000 bp, totalling 25,000,000 bp. All entries in the parallel trial's `simulation/OUTPUT_SHA256SUMS` passed checksum verification, including the seven FASTQs, ground-truth and contamination files, simulation QC and metadata tables, human-window manifest, execution manifest and original simulator source.

### 3.3 Target read retention

The regenerated component-yield table and detector read-level assignment table produced the following target-specific audit:

| Sample / target | Generated target-component reads | Primary target assignments (n; %) | High-confidence retained (n; %) |
|---|---:|---:|---:|
| S01 / *S. aureus* | 9 | 9 (100.00%) | 9 (100.00%) |
| S02 / *P. aeruginosa* | 1,743 | 1,709 (98.05%) | 1,705 (97.82%) |
| S03 / *K. pneumoniae* | 15,035 | 14,727 (97.95%) | 14,699 (97.77%) |

For S02, four primary target assignments were rejected by the high-confidence filters, all for MAPQ below 20. Thirty-four generated target-component reads did not become primary assignments to the expected target.

For S03, 28 primary target assignments were rejected: 22 for low MAPQ and six for low query coverage. No primary S03 target assignments were rejected for approximate identity. A further 308 generated target-component reads did not become primary assignments to the expected target.

For S01, all nine generated *S. aureus* target-component reads were assigned as primary, passed the high-confidence filters and supported a positive sample-level call.

The aggregate summaries do not establish the alternative destination of reads that did not become primary assignments to the expected target. These reads therefore cannot be attributed specifically to host, commensal, contaminant, secondary or unmapped outcomes without a read-level provenance join supporting that interpretation.

### 3.4 Sample-level calls and negative-control calibration

All four negative controls (S04–S07) had zero high-confidence support reads for each target pathogen. The operational threshold for each pathogen was therefore two reads:

`max(minimum support of 2, maximum negative-control support + 1) = 2`

The positive samples had the following high-confidence target support:

| Sample | Expected target | High-confidence target reads | Detector call |
|---|---|---:|---|
| S01 | *S. aureus* | 9 | Present |
| S02 | *P. aeruginosa* | 1,705 | Present |
| S03 | *K. pneumoniae* | 14,699 | Present |
| S04–S06 | None | 0 for each target | Absent |
| S07 | None | 0 for each target | Absent |

The operational and cross-fitted evaluation calls agreed across all 21 sample-by-pathogen decisions.

### 3.5 Classification performance

The regenerated seven-sample holdout comprised 21 sample-by-pathogen decisions. All decisions agreed with ground truth: three true positives (TP), no false positives (FP), 18 true negatives (TN) and no false negatives (FN).

| Pathogen | n | TP | FP | TN | FN | Sensitivity | Specificity | PPV | NPV | F1 | Accuracy | Balanced accuracy | MCC |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| *K. pneumoniae* | 7 | 1 | 0 | 6 | 0 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 |
| *P. aeruginosa* | 7 | 1 | 0 | 6 | 0 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 |
| *S. aureus* | 7 | 1 | 0 | 6 | 0 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 |
| **Pooled** | **21** | **3** | **0** | **18** | **0** | **1.00** | **1.00** | **1.00** | **1.00** | **1.00** | **1.00** | **1.00** | **1.00** |

The pooled point estimates for sensitivity, specificity, positive predictive value (PPV), negative predictive value (NPV), F1-score, accuracy, balanced accuracy and Matthews correlation coefficient (MCC) were each 1.00. These are observed results from this synthetic holdout, not estimates of clinical diagnostic performance.

Exact two-sided 95% Clopper–Pearson intervals at the sample–pathogen decision level were wide. Pooled sensitivity and PPV were each 3/3 (29.2–100%); specificity and NPV were each 18/18 (81.5–100%). For each pathogen, sensitivity was 1/1 (2.5–100%) and specificity was 6/6 (54.1–100%).

These intervals require qualification. Multiple pathogen decisions were generated from the same underlying samples. In particular, the 18 pooled negative decisions are not equivalent to 18 independent biological specimens because the same samples contribute negative decisions for more than one pathogen. The pooled specificity and NPV intervals are unadjusted decision-level intervals and should be interpreted descriptively, not as cluster-adjusted estimates based on 18 independent specimens.

Because the rule-based detector emits fixed-threshold binary sample calls rather than continuous scores, ROC and precision–recall curves were not informative for this evaluation.

---

## 4. Error analysis and self-critique

At the sample–pathogen decision level, no false-positive or false-negative classifications occurred in the regenerated benchmark.

Read-level analysis distinguished failure to obtain a primary target assignment from rejection of a primary target assignment by the high-confidence filters. Relative to generated target-component reads, 34 S02 reads and 308 S03 reads did not become primary assignments to their expected targets. The aggregate summaries do not identify their alternative outcomes, so they cannot be attributed specifically to host, commensal, contaminant, secondary or unmapped alignments.

Among primary target assignments rejected by the high-confidence filters, S02 had four reads below the MAPQ threshold. S03 had 22 reads below the MAPQ threshold and six below the query-coverage threshold. No S03 primary target assignments were rejected for approximate identity. These read-level exclusions did not cause sample-level false-negative calls: both samples retained sufficient high-confidence target support to be called positive.

The low-load *S. aureus* sample yielded only nine generated target-component reads, all nine of which were assigned as primary and high-confidence target reads. This demonstrates successful classification in this particular simulated instance, but it does not establish a general limit of detection or the probability of detection at 10 copies/mL.

Because each pathogen was simulated at a different load, organism-specific effects cannot be separated from load effects. The read-level audit also does not establish that each unassigned or rejected read was caused by a particular sequencing artefact.

The benchmark has several simulation limitations. The fixed Badread model cannot represent the full variability of sequencing runs, chemistry, basecalling or library preparation. The human host background comprised 100 non-overlapping 250-kb windows (25 Mb) selected from GRCh38.p14 primary chromosomes 1–22 and X. The realised windows represented 21 chromosomes; they did not constitute the complete human genome. The simulator selected chromosomes with probabilities proportional to reference length, drew window starts using a seeded pseudorandom generator, and rejected overlapping intervals. Chromosome Y was excluded because donor sex was not specified.

Each pathogen was represented by one reference strain, limiting assessment of within-species diversity. The AM1 contaminant was represented by chromosome NC_012808.1 only; plasmid replicons were omitted because their copy-number ratios were not specified, avoiding unsupported abundance assumptions. AM1 was deliberately included in every sample, which simplifies the variability of real laboratory contamination.

Finally, the copies/mL-to-depth calibration was non-physical. The parallel holdout used four deterministic sub-run seeds for the S03 10× component. The aggregate requested depth and declared simulation parameters were retained, but its random reads were not byte-identical to a single 10× Badread execution. The present run did not test alternative error models or provide clinical validation. Badread logs confirm the configured error model; they do not establish realised substitution, insertion or deletion rates in this holdout.

---

## 5. Clinical failure modes and mitigations

**Low pathogen burden masked by host cfDNA.** A true infection may yield too few independent microbial reads and be missed, particularly after extraction loss or when host DNA dominates. Potential mitigations include larger plasma input, validated host depletion or pathogen enrichment, deeper sequencing, replicate extractions, internal controls and a low-evidence/no-call pathway with targeted PCR confirmation.

**False identification from related organisms or contamination.** Conserved regions, reference bias, chimeric reads or reagent contaminants may create misleading assignments. Potential mitigations include a curated competitive reference panel, species-discriminating loci, independent multi-read evidence, extraction blanks and orthogonal confirmation before clinical action.

These are potential clinical failure modes and proposed mitigations; they were not experimentally measured by the present synthetic benchmark.

---

## 6. Next steps

**Priority 1 — Expand biological and load diversity.** Generate independent sample-level simulations and replicates across multiple strains, a wider range of pathogen loads, related organisms, host backgrounds, commensals and negative controls. Matched loads across organisms would separate load effects from organism effects and support more defensible detection-limit estimates.

**Priority 2 — Expand error-model and reference-panel stress testing.** Test alternative ONT error and quality models, identity distributions, fragment lengths, chimera rates and sequencing depths. Expand the reference panel to include additional strain diversity, near-neighbour species, more complete host references and documented contaminant replicons. Evaluate the frozen detector criteria across these conditions before considering clinical application.

---

## Conclusion

A seven-sample synthetic ONT taxonomic classification benchmark was regenerated using a four-worker parallel workflow and evaluated with a competitive, rule-based minimap2 detector. Complete regeneration took 570.96 seconds (9.52 minutes), meeting the assignment's ≤600-second requirement on the tested VM.

The regenerated dataset passed FASTQ length validation, component-to-sample reconciliation, unique-read-ID checks, host-panel identity checks and output checksum verification. The detector correctly classified all 21 sample–pathogen decisions, with three true positives, zero false positives, 18 true negatives and zero false negatives. High-confidence target-read retention was 100.00% for S01, 97.82% for S02 and 97.77% for S03.

The wide exact confidence intervals, repeated sample contributions to pooled negative decisions, one positive sample per pathogen, different simulated loads and simplified reference and error-model design limit the strength of inference. The benchmark supports technical feasibility and reproducibility under the specified synthetic conditions, not clinical validity, broad generalisability or a measured limit of detection.

---

## Figure caption

**Figure 1. Independent-seed parallel holdout classification performance and high-confidence target-read retention.** Panel A presents pooled point estimates and exact two-sided 95% Clopper–Pearson confidence intervals for sensitivity, specificity, positive predictive value (PPV) and negative predictive value (NPV). The pooled intervals are calculated at the sample–pathogen decision level and are not adjusted for repeated decisions from the same sample. Panel B presents high-confidence target-read retention, calculated as high-confidence assignments divided by generated target-component reads: S01, 9/9 (100.00%); S02, 1,705/1,743 (97.82%); and S03, 14,699/15,035 (97.77%). These are read-level retention proportions, not sample-level diagnostic sensitivity estimates or clinical limits of detection.

## References

1. Wick RR, Judd LM, Holt KE. Badread: simulation of errors in long-read sequencing. *J Open Source Softw.* 2019;4(36):1316. doi:10.21105/joss.01316.
2. Li H. Minimap2: pairwise alignment for nucleotide sequences. *Bioinformatics.* 2018;34(18):3094–3100. doi:10.1093/bioinformatics/bty191.
3. National Center for Biotechnology Information. RefSeq accessions used: *S. aureus* NC_007793.1; *P. aeruginosa* NC_002516.2; *K. pneumoniae* NC_009648.1; *S. epidermidis* NC_004461.1; *M. extorquens* AM1 simulation chromosome NC_012808.1; and GRCh38.p14 primary human chromosomes 1–22 and X.
