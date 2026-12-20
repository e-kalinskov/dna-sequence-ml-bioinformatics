# Data policy

- `synthetic/`: generated datasets. Reproducible generation code belongs in source/notebooks.
- `real_genome/`: reference FASTA/GFF3 files are downloaded from NCBI and are not committed by default. Keep accession, assembly version, source URLs, retrieval date, and SHA-256 checksums in a small provenance manifest. Respect source terms and avoid committing large data files.

The first planned reference is *E. coli* K-12 MG1655, RefSeq assembly `GCF_000005845.2`. No real-genome analysis results are claimed until the experiment is implemented and run.
