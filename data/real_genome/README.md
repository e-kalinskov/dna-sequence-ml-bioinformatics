# Real-genome experiment (NCBI RefSeq)

This is the first real-data experiment planned for *E. coli* K-12 MG1655, RefSeq assembly `GCF_000005845.2`, chromosome accession `NC_000913.3`.

## Run locally or in Colab

From the repository root:

```bash
python scripts/run_real_genome_experiment.py
```

The script downloads the matching genomic FASTA and GFF3 files from NCBI RefSeq into `data/real_genome/`, records URLs and SHA-256 hashes, and writes metrics to `results/real_genome/ecoli_k12_grouped_baseline.json`.

## Label and sampling policy

- CDS windows: at least 90% of a 300 bp non-overlapping window overlaps annotated CDS.
- Intergenic windows: at most 10% overlaps the union of annotated gene/pseudogene intervals.
- Mixed windows and windows containing ambiguous bases are discarded.
- GFF3 1-based inclusive coordinates are converted to 0-based half-open coordinates.
- Windows are assigned to 100 kb genomic blocks. A GroupShuffleSplit keeps blocks separate between training and test.
- The script searches deterministic candidate splits and stops if both classes cannot be represented in both partitions.

## Interpretation

This is a within-reference, chromosome-block holdout, not independent-strain validation. It is not a promoter classifier. Reported metrics must come from an actual run and must not be filled in manually. A second *E. coli* strain/assembly is required for external generalization claims.

Large reference data are not committed. Keep downloaded data local and retain the generated JSON provenance report when sharing results.
