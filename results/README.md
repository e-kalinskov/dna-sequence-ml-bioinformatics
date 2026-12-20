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

### Published comparison

The [workflow run](https://github.com/e-kalinskov/dna-sequence-ml-bioinformatics/actions/runs/50624835451) produced the archived [protocol v2 JSON](published/ecoli_k12_model_comparison.json) on 20 December 2026. The downloaded artifact was verified against its SHA-256 digest; the file is retained unmodified.

There were 11,509 retained windows (11,242 CDS, 267 intergenic). The test partition contained 2,381 CDS and 56 intergenic examples. Training and test groups were disjoint, and the compressed reference hashes matched protocol v1.

| Model | Accuracy | Balanced accuracy | Macro F1 | Intergenic F1 | Intergenic AP |
| --- | ---: | ---: | ---: | ---: | ---: |
| Majority | 0.9770 | 0.5000 | 0.4942 | 0.0000 | 0.0230 |
| GC logistic | 0.9056 | 0.8994 | 0.6262 | 0.3030 | 0.3831 |
| 3-mer logistic | 0.9417 | 0.9353 | 0.6960 | 0.4228 | 0.6453 |
| 3-mer Random Forest | 0.9824 | 0.7992 | 0.8018 | 0.6126 | 0.6318 |

The minority-class prevalence was 56 / 2,437 (2.30%), equivalent to the majority model's average precision with constant minority scores. The GC-only logistic model provides a useful composition benchmark. Canonical 3-mer logistic regression had the strongest average precision and balanced accuracy on this split, while Random Forest had the strongest minority F1 and macro F1 at its default decision rule.

The seven additional intergenic windows and potentially different package versions make direct v1/v2 performance differences unsuitable as a controlled estimate of improvement. The stronger comparison is among models evaluated on the *same* protocol v2 partition.

Recreate the published figure from the archived JSON:

```bash
python -m scripts.plot_comparison
```

## Controlled sequence-noise robustness

This exploratory follow-up retains the protocol-v2 annotation and split. Four clean-trained baselines and a fixed training-only augmented 3-mer logistic model are evaluated on identical perturbed holdout windows. Reference labels are inherited from the source windows; the experiment does not assert that substitutions preserve biological function.

- Fixed substitution budgets: 0, 1, 3, 6, 15 and 30 of 300 bases (0–10%); positions are sampled without replacement, and replacements are uniform among the three alternatives.
- Five independent random realizations per nonzero budget, matched across models; seed schedule is recorded. At zero noise only one deterministic evaluation is necessary.
- Training-only defense: exactly one extra copy per training window with three random substitutions; no held-out windows are augmented for fitting.
- Reverse-complement test: compare predictions and intergenic scores with those of the clean sequence.
- Metrics: balanced accuracy, macro F1, intergenic recall/precision/F1/AP, confusion matrices, class-specific and overall prediction flips relative to each model's own clean prediction, and new/corrected errors.
- Error bars are population standard deviations over five random realizations on the same holdout, **not** confidence intervals for generalization to other genomes or splits.

Run the commands in the main README. Generated outputs are `results/real_genome/ecoli_k12_noise_robustness.json` and `results/real_genome/noise_robustness.png`. The pinned analysis dependencies match the model/numerical versions recorded in the protocol-v2 report. This protocol evaluates non-adaptive random noise, not adversarial optimization, and does not establish biological or cross-strain robustness.
