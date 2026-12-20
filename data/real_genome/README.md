# Reference data: NCBI RefSeq

The real-genome study uses *E. coli* K-12 MG1655, RefSeq assembly `GCF_000005845.2`, chromosome `NC_000913.3`.

## Run locally or in Colab

From the repository root:

```bash
python -m scripts.run_real_genome_experiment
```

The script downloads the matching genomic FASTA and GFF3 from the same NCBI RefSeq assembly directory. Downloads are first written to temporary files. Before parsing, SHA-256 hashes of the compressed files are checked against the first archived experiment. The script stops on a mismatch rather than silently accepting changed data. If NCBI updates the files, review the new annotation and document a new input version before rerunning.

Source URLs and exact expected hashes are recorded in the [original report](../../results/published/ecoli_k12_grouped_baseline.json). This confirms consistency with the archived run, not independent source authentication.

## Label and sampling policy

- CDS windows: at least 90% of a 300 bp non-overlapping window overlaps annotated CDS.
- Intergenic windows: at least 90% lies outside the union of annotated gene/pseudogene intervals.
- Mixed windows, windows containing ambiguous bases, and incomplete windows are discarded.
- GFF3 1-based inclusive coordinates are converted to 0-based half-open coordinates.
- Windows do not cross 100 kb genomic-block boundaries. A deterministic GroupShuffleSplit (seed 42) finds a split with both classes in each partition.
- Protocol v2 includes exact 90% intergenic purity; the archived v1 run had a floating-point boundary issue.

## Interpretation

This is a within-reference, chromosome-block holdout, not independent-strain validation. Genomic block separation reduces local leakage but cannot rule out homology or similarity across blocks. This is not a promoter classifier.

Large reference data are not committed. Keep downloaded data local and retain the generated JSON provenance report when sharing results.

## Additional reference assemblies

For frozen model transfer, two target chromosomes are selected before evaluating their results. Neither provides training windows or tuning labels:

| Reference | RefSeq assembly | Chromosome |
| --- | --- | --- |
| *E. coli* K-12 W3110 | GCF_000010245.2 | [NC_007779.1](https://www.ncbi.nlm.nih.gov/nuccore/NC_007779.1) |
| *B. subtilis* 168 | GCF_000009045.1 | [NC_000964.3](https://www.ncbi.nlm.nih.gov/nuccore/NC_000964.3) |

FASTA and GFF3 are downloaded from the corresponding RefSeq assembly directory. Their MD5 values matched the NCBI manifest at initial retrieval; SHA-256 values of the compressed files are pinned in `scripts/run_validation_experiment.py` and checked on every run. As in earlier protocols, local hashes enforce reproducibility, not signed source authentication. Target windows use the same 300 bp, 90% purity and 100 kb block protocol. Exact source matches on both strands (including circular wrap) are counted before computing a no-exact-match sensitivity subset; high sequence similarity may still exist.
