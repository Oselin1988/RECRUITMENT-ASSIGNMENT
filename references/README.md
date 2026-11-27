# Simulation reference inputs

The simulator requires the following reference FASTA files in this
directory structure. They are not committed because the human
GRCh38.p14 primary-chromosome reference is too large for ordinary
GitHub repository storage.

human/Homo_sapiens_GRCh38.p14_primary_chromosomes.fna

bacteria/Klebsiella_pneumoniae_MGH78578_NC_009648.1.fna
bacteria/Pseudomonas_aeruginosa_PAO1_NC_002516.2.fna
bacteria/Staphylococcus_aureus_USA300_FPR3757_NC_007793.1.fna
bacteria/Staphylococcus_epidermidis_ATCC12228_NC_004461.1.fna
bacteria/Methylorubrum_extorquens_AM1_NC_012808.1.fna

The FASTA files must be obtained from the corresponding RefSeq
accessions and placed at these paths. The regeneration script can
also link them from an existing local reference directory by setting
ONT_REFERENCE_DIR to that directory.
