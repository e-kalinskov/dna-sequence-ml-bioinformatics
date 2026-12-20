# Experiment results

## Archived initial run (protocol v1)

The [original JSON](published/ecoli_k12_grouped_baseline.json) was exported from the Colab run on 20 December 2026 and is retained byte-for-byte. The report's UTC timestamp, accession, source URLs and compressed-input SHA-256 checksums are recorded in that file. The report does not record an exact code revision or installed package versions; these are added to the follow-up protocol.

The test partition contains 2,436 windows: 2,381 CDS and 55 intergenic.

### Confusion matrix

Rows are annotated classes; columns are predicted classes.

| Actual / predicted | CDS | Intergenic |
| --- | ---: | ---: |
| CDS | 2,375 | 6 |
| Intergenic | 39 | 16 |

### Interpretation

- Accuracy: 98.15% (2,391 correct predictions).
- Majority predictor accuracy: 97.74% (2,381 / 2,436).
- Balanced accuracy: 64.42% (mean of the two class recalls).
- Macro F1: 0.703.
- Intergenic precision: 72.73%; recall: 29.09%; F1: 0.416.
- ROC-AUC (CDS positive class): 0.9795.

The model rarely predicts the minority class. Its accuracy advantage over the majority prediction is only about 0.41 percentage points. The rank-based ROC-AUC and threshold-based recall address different questions. An intergenic-focused precision-recall analysis is needed; average precision cannot be reconstructed from this confusion matrix alone.

The v1 implementation compared gene coverage to `1.0 - 0.90`, which can exclude exactly 10% gene coverage due to floating-point rounding. Protocol v2 uses the fraction outside genes directly and includes windows exactly at the 90% boundary. V2 is a separate comparison; it should not be represented as a reproduction with an identical set of windows.

## Follow-up (protocol v2)

Run from the root:

```bash
python -m scripts.run_real_genome_experiment
```

The report is written to `results/real_genome/ecoli_k12_model_comparison.json`. All models use an identical split within this run. Compare average precision against the intergenic prevalence in the test set. As the earlier test results informed this follow-up, it is exploratory, not a final unbiased test for model selection.

Only actual, reviewed run outputs belong in `published/`. Generated outputs remain local or are available as workflow artifacts.
