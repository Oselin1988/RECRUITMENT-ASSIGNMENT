from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
from docx import Document
from docx.shared import Inches, Pt, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT, WD_CELL_VERTICAL_ALIGNMENT
from docx.enum.section import WD_SECTION
from docx.oxml import OxmlElement
from docx.oxml.ns import qn

OUT = Path('/mnt/data')

# ---------------- Figure ----------------
fig, axes = plt.subplots(1, 2, figsize=(10.8, 4.6), constrained_layout=True)

# Panel A: observed metrics with exact confidence intervals
metrics = ['Sensitivity', 'Specificity', 'PPV', 'NPV']
values = np.array([1.0, 1.0, 1.0, 1.0])
low = np.array([0.292, 0.815, 0.292, 0.815])
upper_err = values - low
x = np.arange(len(metrics))
axes[0].errorbar(values, x, xerr=[upper_err, np.zeros_like(upper_err)], fmt='o', capsize=4)
axes[0].set_yticks(x, metrics)
axes[0].invert_yaxis()
axes[0].set_xlim(0, 1.04)
axes[0].set_xlabel('Observed proportion')
axes[0].set_title('A. Sample–pathogen decisions')
axes[0].grid(axis='x', alpha=0.25)
for i, label in enumerate(['3/3', '18/18', '3/3', '18/18']):
    axes[0].annotate(label, (1.0, i), xytext=(-8, 9), textcoords='offset points', ha='right', fontsize=8)

# Panel B: high-confidence target-read retention
sample_labels = ['S01 · S. aureus', 'S02 · P. aeruginosa', 'S03 · K. pneumoniae']
retention = np.array([100.00, 97.82, 97.77])
axes[1].barh(sample_labels, retention)
axes[1].invert_yaxis()
axes[1].set_xlim(0, 105)
axes[1].set_xlabel('High-confidence reads / generated target reads (%)')
axes[1].set_title('B. Positive-sample read retention')
axes[1].grid(axis='x', alpha=0.25)
for i, v in enumerate(retention):
    axes[1].text(v + 0.7, i, f'{v:.2f}%', va='center', fontsize=8)

fig.suptitle('Parallel ONT benchmark: classification and target-read retention', fontsize=12)
fig.savefig(OUT / 'assignment_results_figure.png', dpi=300, bbox_inches='tight')
plt.close(fig)

# ---------------- Text content ----------------
sections = [
('1. Simulation design', [
"We modelled seven synthetic metagenomic samples: S01 contained Staphylococcus aureus (10 copies/mL; nominal 0.01×), S02 Pseudomonas aeruginosa (1,000 copies/mL; 1×), and S03 Klebsiella pneumoniae (10,000 copies/mL; 10×); S04–S06 were healthy-donor negatives and S07 an extraction blank. The hard case was low-load S01, where only a small number of target reads had to be distinguished from host, commensal and contaminant background.",
"The six plasma-like samples contained a human GRCh38.p14-derived 25-Mb host panel (1×; 100 non-overlapping 250-kb windows) and Staphylococcus epidermidis (0.05×). Methylorubrum extorquens AM1 chromosome NC_012808.1 was included at 0.005× in all seven samples, including the blank. The host panel was a subset of the human genome; AM1 plasmids were documented but not simulated because copy-number assumptions were unavailable.",
"Badread v0.4.2 [1] used the nanopore2023 error and Q-score models, identity distribution 92/99/3 (mean/maximum/SD), and gamma-distributed fragment lengths with mean/SD 3,500/1,800 bp; reads outside 500–10,000 bp were discarded. Junk, random and chimera rates were each configured at 1%; adapter and glitch behaviour followed Badread settings. The 92% mean identity was a deliberately degraded stress-test setting. Copies/mL-to-depth conversion (copies/mL × 0.001) was an arbitrary simulation calibration, not a physical plasma-to-coverage model."
]),
('2. Method', [
"We used rule-based competitive reference mapping rather than a trained classifier. Minimap2 v2.31-r1302 [2] (`map-ont`) mapped reads against a combined panel of the three pathogens, host windows, S. epidermidis and AM1. Secondary alignments were emitted (maximum 20; score ratio 0.5), but detector attribution used primary alignments only. A primary target assignment was high-confidence at MAPQ ≥20, aligned query fraction ≥0.50 and approximate identity ≥0.75. Query fraction was aligned query bases/read length (capped at 1); identity was approximated from CIGAR/NM information.",
"A pathogen was called present when high-confidence support was at least max(2, maximum corresponding negative-control support + 1). Four negative controls (S04–S07) were used for calibration; in cross-fitted evaluation, each negative control was assessed using the other three, while positive samples used all four. Ground truth was loaded only after mapping, filtering and calls, for evaluation only. As this was a threshold rule rather than model training, class weighting and resampling were not applicable. Long-read error was addressed through the Badread stress-test model, competitive mapping and alignment-quality filters. MAPQ 20 was explicitly supplied; its original selection rationale was not documented.",
"For regeneration, 25 independent Badread jobs ran with four concurrent workers. S03 K. pneumoniae was split into four deterministic 2.5× sub-runs (aggregate requested depth 10×); other components retained their original component seeds. The parallel run used independent seed 20261126 and preserved the human host-window FASTA and manifest exactly. Split-run reads are not byte-identical to a single 10× run."
]),
('3. Results', [
"Complete regeneration, including validation, metadata and checksums, took 570.96 seconds (9.52 min), meeting the ≤600-s requirement by 29.04 s. Seven FASTQs contained 59,778 reads; all reads were 500–10,000 bp, identifiers were unique, component counts reconciled with sample totals, and all 20 checksum entries passed. The 100-window (25-Mb) host FASTA and window manifest were byte-identical to the corrected original holdout panel.",
"All 21 sample–pathogen decisions agreed with ground truth: three true positives, zero false positives, 18 true negatives and zero false negatives (TP=3, FP=0, TN=18, FN=0). Sensitivity, specificity, PPV, NPV, F1, accuracy, balanced accuracy and MCC were each 1.00. Per pathogen, each had 1/1 positive and 6/6 negative decisions. The pooled exact two-sided 95% Clopper–Pearson intervals were 29.2–100% for sensitivity and PPV (3/3), and 81.5–100% for specificity and NPV (18/18). These are descriptive decision-level intervals: negative decisions share the same underlying samples and are not 18 independent biological specimens.",
"Generated / primary-assigned / high-confidence target reads were S01: 9/9/9; S02: 1,743/1,709/1,705; and S03: 15,035/14,727/14,699 (97.77% high-confidence retention for S03). Figure 1 summarises classification estimates and target-read retention."
]),
('4. Error analysis & self-critique', [
"No sample-level false positives or false negatives occurred. At read level, 34 S02 and 308 S03 generated target-component reads did not become primary assignments to their expected targets; the available aggregate summaries do not establish their alternative destinations, so they cannot be attributed specifically to host, commensal, contaminant or unmapped categories. Of primary target assignments rejected by the confidence filters, S02 had four low-MAPQ reads; S03 had 22 low-MAPQ and six low-query-coverage reads. S01 retained all nine generated target reads, but this single simulated instance does not establish a limit of detection.",
"Likely artefact-sensitive features include the fixed Badread error model, selected read-length distribution, single reference strain per pathogen, simplified 25-Mb host panel, and deliberate AM1 chromosome-only contamination. Different pathogen loads prevent separation of organism effects from load effects. The copies/mL calibration is non-physical. Only one positive sample per pathogen was tested; no clinical samples or alternative error models were evaluated. Perfect benchmark metrics therefore do not imply clinical diagnostic accuracy or generalisation."
]),
('5. Next steps', [
"1. **10× more data:** generate independent sample-level replicates across multiple strains and a broader, matched pathogen-load series; vary host backgrounds, commensals and negative-control contamination. This would help separate organism-specific effects from load effects and provide more informative estimates of detection probability.",
"2. **10× more compute:** expand stress testing across alternative ONT error/Q-score models, identity and read-length distributions, chimera rates, related-species references and contaminant backgrounds. Re-evaluate the frozen detector on these conditions and, where suitable independent data are available, assess transfer beyond the synthetic benchmark."
])]

# Build markdown
md_lines = ["# Parallel ONT taxonomic classification benchmark", "", "**Assignment report** | Independent-seed dataset | 27 November 2026", ""]
import re
for heading, paras in sections:
    md_lines += [f"## {heading}", ""]
    for p in paras:
        p = re.sub(r'(?<![A-Za-z])(Staphylococcus aureus|Pseudomonas aeruginosa|Klebsiella pneumoniae|Staphylococcus epidermidis|Methylorubrum extorquens|S\. aureus|P\. aeruginosa|K\. pneumoniae|S\. epidermidis|M\. extorquens)(?![A-Za-z])', r'*\1*', p)
        md_lines += [p, ""]
md_lines += ["## Figure 1", "", "![Figure 1: Classification performance and target-read retention](assignment_results_figure.png)", "", "**Figure 1.** Panel A shows observed sample–pathogen classification proportions with exact two-sided 95% Clopper–Pearson intervals (descriptive decision-level intervals); panel B shows high-confidence target-read retention among generated target-component reads. The pooled negative-decision intervals are not adjusted for dependence among decisions from the same sample.", "", "## References", "", "1. Wick RR, Judd LM, Holt KE. Badread: simulation of errors in long-read sequencing. *J Open Source Softw.* 2019;4(36):1316. doi:10.21105/joss.01316.", "2. Li H. Minimap2: pairwise alignment for nucleotide sequences. *Bioinformatics.* 2018;34(18):3094–3100. doi:10.1093/bioinformatics/bty191.", "3. NCBI RefSeq records used: NC_007793.1, NC_002516.2, NC_009648.1, NC_004461.1, NC_012808.1 and GRCh38.p14 primary chromosomes 1–22 and X."]
(OUT / 'ASSIGNMENT_SUBMISSION_REPORT.md').write_text('\n'.join(md_lines), encoding='utf-8')

# ---------------- DOCX ----------------
doc = Document()
sec = doc.sections[0]
sec.page_width = Inches(8.27)
sec.page_height = Inches(11.69)
sec.top_margin = Inches(0.55)
sec.bottom_margin = Inches(0.52)
sec.left_margin = Inches(0.66)
sec.right_margin = Inches(0.66)
sec.header_distance = Inches(0.25)
sec.footer_distance = Inches(0.25)

styles = doc.styles
normal = styles['Normal']
normal.font.name = 'Arial'
normal.font.size = Pt(10)
normal.paragraph_format.space_after = Pt(4.0)
normal.paragraph_format.line_spacing = 1.05

import re

def add_rich_text(paragraph, text):
    # Render **bold** phrases and italicise organism binomials in Word.
    pattern = re.compile(r'(\*\*.*?\*\*|Staphylococcus aureus|Pseudomonas aeruginosa|Klebsiella pneumoniae|Staphylococcus epidermidis|Methylorubrum extorquens|S\. aureus|P\. aeruginosa|K\. pneumoniae|S\. epidermidis|M\. extorquens)')
    pos = 0
    for match in pattern.finditer(text):
        if match.start() > pos:
            paragraph.add_run(text[pos:match.start()])
        token = match.group(0)
        if token.startswith('**') and token.endswith('**'):
            run = paragraph.add_run(token[2:-2])
            run.bold = True
        else:
            run = paragraph.add_run(token)
            run.italic = True
        pos = match.end()
    if pos < len(text):
        paragraph.add_run(text[pos:])

for stylename, size in [('Heading 1', 12), ('Heading 2', 10.5)]:
    st = styles[stylename]
    st.font.name = 'Arial'
    st.font.size = Pt(size)
    st.font.bold = True
    st.font.color.rgb = RGBColor(31, 55, 78)
    st.paragraph_format.space_before = Pt(5)
    st.paragraph_format.space_after = Pt(2.2)
    st.paragraph_format.keep_with_next = True

# header/footer
header = sec.header.paragraphs[0]
header.alignment = WD_ALIGN_PARAGRAPH.RIGHT
r = header.add_run('ONT TAXONOMIC CLASSIFICATION | ASSIGNMENT REPORT')
r.font.name = 'Arial'; r.font.size = Pt(7); r.font.color.rgb = RGBColor(100,100,100)
footer = sec.footer.paragraphs[0]
footer.alignment = WD_ALIGN_PARAGRAPH.CENTER
r = footer.add_run('Independent-seed synthetic benchmark')
r.font.name = 'Arial'; r.font.size = Pt(7); r.font.color.rgb = RGBColor(110,110,110)

p = doc.add_paragraph()
p.alignment = WD_ALIGN_PARAGRAPH.CENTER
p.paragraph_format.space_after = Pt(1)
r = p.add_run('Parallel ONT taxonomic classification benchmark')
r.bold = True; r.font.name = 'Arial'; r.font.size = Pt(16); r.font.color.rgb = RGBColor(31,55,78)
p = doc.add_paragraph()
p.alignment = WD_ALIGN_PARAGRAPH.CENTER
p.paragraph_format.space_after = Pt(5)
r = p.add_run('Assignment report | Independent-seed dataset | 27 November 2026')
r.italic = True; r.font.size = Pt(8); r.font.color.rgb = RGBColor(90,90,90)

# add heading+paragraphs until page break at section 3
for idx, (heading, paras) in enumerate(sections):
    if idx == 2:
        doc.add_page_break()
    h = doc.add_paragraph(style='Heading 1')
    h.add_run(heading)
    for para in paras:
        pp = doc.add_paragraph()
        pp.paragraph_format.widow_control = True
        pp.paragraph_format.keep_together = False
        add_rich_text(pp, para)

# Separate figure page (excluded from 2-page body)
doc.add_page_break()
h = doc.add_paragraph(style='Heading 1')
h.add_run('Figure 1. Classification performance and target-read retention')
p = doc.add_paragraph()
p.alignment = WD_ALIGN_PARAGRAPH.CENTER
p.paragraph_format.space_after = Pt(3)
p.add_run().add_picture(str(OUT / 'assignment_results_figure.png'), width=Inches(6.8))
caption = doc.add_paragraph()
caption.paragraph_format.space_before = Pt(2)
caption.paragraph_format.space_after = Pt(3)
rr = caption.add_run('Panel A. Observed sample–pathogen classification proportions with exact two-sided 95% Clopper–Pearson intervals. Panel B. High-confidence target-read retention among generated target-component reads. The pooled negative-decision intervals are descriptive and are not adjusted for repeated decisions from the same sample.')
rr.italic = True; rr.font.size = Pt(8)

# Separate references page (excluded from 2-page body)
doc.add_page_break()
h = doc.add_paragraph(style='Heading 1'); h.add_run('References')
refs = [
'1. Wick RR, Judd LM, Holt KE. Badread: simulation of errors in long-read sequencing. J Open Source Softw. 2019;4(36):1316. doi:10.21105/joss.01316.',
'2. Li H. Minimap2: pairwise alignment for nucleotide sequences. Bioinformatics. 2018;34(18):3094–3100. doi:10.1093/bioinformatics/bty191.',
'3. National Center for Biotechnology Information. RefSeq records used: NC_007793.1, NC_002516.2, NC_009648.1, NC_004461.1, NC_012808.1 and GRCh38.p14 primary chromosomes 1–22 and X.'
]
for ref in refs:
    p = doc.add_paragraph(ref)
    p.paragraph_format.space_after = Pt(5)

# core properties
doc.core_properties.title = 'Parallel ONT Taxonomic Classification Benchmark — Assignment Report'
doc.core_properties.subject = 'Two-page assignment report with separate figure and references'
doc.core_properties.author = ' '

doc.save(OUT / 'ASSIGNMENT_SUBMISSION_REPORT.docx')
print('Created: ASSIGNMENT_SUBMISSION_REPORT.docx')
print('Created: ASSIGNMENT_SUBMISSION_REPORT.md')
print('Created: assignment_results_figure.png')
