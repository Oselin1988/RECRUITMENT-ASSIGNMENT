# Reference Data Requirements

The deterministic Oxford Nanopore simulation requires six reference
sequence inputs obtained from public NCBI RefSeq resources.

The reference FASTA files are maintained outside this Git repository
because the human GRCh38.p14 primary-chromosome FASTA is approximately
3.14 GB. They are not committed as repository files.

## Required directory structure

The reference directory supplied to the regeneration workflow must
contain:

```text
references/
├── human/
│   └── Homo_sapiens_GRCh38.p14_primary_chromosomes.fna
└── bacteria/
    ├── Klebsiella_pneumoniae_MGH78578_NC_009648.1.fna
    ├── Pseudomonas_aeruginosa_PAO1_NC_002516.2.fna
    ├── Staphylococcus_aureus_USA300_FPR3757_NC_007793.1.fna
    ├── Staphylococcus_epidermidis_ATCC12228_NC_004461.1.fna
    └── Methylorubrum_extorquens_AM1_NC_012808.1.fna
```

## Reference accessions

| Reference | NCBI RefSeq accession |
|---|---|
| Human GRCh38.p14 | GCF_000001405.40 |
| Klebsiella pneumoniae MGH78578 | NC_009648.1 |
| Pseudomonas aeruginosa PAO1 | NC_002516.2 |
| Staphylococcus aureus USA300 FPR3757 | NC_007793.1 |
| Staphylococcus epidermidis ATCC 12228 | NC_004461.1 |
| Methylorubrum extorquens AM1 chromosome | NC_012808.1 |

Only the specified AM1 chromosome is used for simulated
contamination. The other AM1 replicons are not required by this
simulation.

## Configuring the reference directory

The regeneration launcher accepts the reference directory through
the ONT_REFERENCE_DIR environment variable.

For example:

```bash
export ONT_REFERENCE_DIR=/absolute/path/to/references
```

The launcher also has a VM-specific default reference path:

```text
/mnt/data/BioAI_ONT_Assignment/independent_holdout_20261126/references
```

Set ONT_REFERENCE_DIR when using a different reference location.

## Reference indexing

The simulator uses samtools faidx to index the human reference
when the corresponding .fai index is not already available.

The index is generated locally and does not need to be committed.

## Regeneration

After obtaining and arranging all six reference files in the
directory structure above, activate the required bioai_ont
environment and run the project launcher:

```bash
./reproducibility/regenerate.sh
```

The validated software versions are Badread 0.4.2 and samtools 1.25.

The simulation uses the fixed random seed 20261126.

Generated FASTQ files and reference FASTA sequences are not
maintained as static files in this repository.
