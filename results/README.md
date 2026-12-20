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

### Measured robustness results

The [successful GitHub Actions run](https://github.com/e-kalinskov/dna-sequence-ml-bioinformatics/actions/runs/50626021512) produced the archived [JSON](published/ecoli_k12_noise_robustness.json) and [figure](published/noise_robustness.png). Its artifact ZIP SHA-256 was verified (`533036f3ed3f07259500750ed4d90c02a6a7cd597e1e85fd4c2243bd980e4de6`). Both files are retained unchanged. The run used Python 3.11.18, numpy 2.4.6, pandas 3.1.2 and scikit-learn 1.9.1. The input hashes, class counts, block membership, and all four baseline clean confusion matrices match the archived protocol-v2 comparison. A separate local run using the same numerical/ML versions and Python 3.12.16 produced identical model results and source hashes.

Mean scores at 10% substitutions (30 of 300 bases), across five fixed noise realizations, alongside clean scores:

| Model | Balanced accuracy clean → noisy | Intergenic recall clean → noisy | Intergenic precision clean → noisy | Intergenic AP clean → noisy | Flip rate (all / intergenic) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Majority | 0.5000 → 0.5000 | 0.0000 → 0.0000 | 0.0000 → 0.0000 | 0.0230 → 0.0230 | 0.0000 / 0.0000 |
| GC logistic | 0.8994 → 0.8978 | 0.8929 → 0.8929 | 0.1825 → 0.1776 | 0.3831 → 0.3684 | 0.0294 / 0.0357 |
| 3-mer logistic | 0.9353 → 0.8960 | 0.9286 → 0.9429 | 0.2737 → 0.1282 | 0.6453 → 0.5440 | 0.1133 / 0.0571 |
| 3-mer Random Forest | 0.7992 → 0.7196 | 0.6071 → 0.4464 | 0.6182 → 0.6004 | 0.6318 → 0.5328 | 0.0126 / 0.2464 |
| 3-mer logistic + augmentation | 0.9357 → 0.8963 | 0.9286 → 0.9393 | 0.2766 → 0.1309 | 0.6486 → 0.5451 | 0.1092 / 0.0607 |

Interpretation:

- GC-only logistic has relatively stable balanced accuracy but low intergenic precision even on clean data. Stability does not by itself establish useful classification.
- 3-mer logistic retains high intergenic recall under random noise, but precision and average precision deteriorate. The increased recall is not a general improvement; false positives rise.
- Random Forest's low overall flip rate hides the much higher flip rate among the 56 intergenic examples. Its minority recall and balanced accuracy fall, although its minority precision remains higher than the logistic models at 10% noise.
- The fixed augmentation produces only a small numerical difference in balanced accuracy (0.8963 versus 0.8960) and AP (0.5451 versus 0.5440) at 10% noise; it does not demonstrate a clear defense benefit. No statistical equivalence or significance claim is made.
- All models return identical class predictions and intergenic scores for the reverse complements of the clean test windows, consistent with strand-invariant features.

The test uses one previously inspected holdout from one reference chromosome and non-adaptive artificial noise. It is not evidence of performance on actual variants, cross-strain generalization, or worst-case adversarial robustness. Repeated grouped evaluation and an independently defined reference assembly are the next validation steps.

To regenerate the figure from the exact published data:

```bash
python -m scripts.plot_robustness --input results/published/ecoli_k12_noise_robustness.json --output results/real_genome/noise_robustness.png
```

## Repeated grouped and cross-reference validation

Five fixed seeds (42–46) define 80/20 genomic-block holdouts of the MG1655 reference; each split preserves disjoint group membership and requires both classes. All four protocol-v2 baselines are trained separately inside each split with the same fixed hyperparameters. The report retains train/test group IDs, class counts, exact strand-canonical training-window overlap counts, every metric and split-level mean/SD/range. Overlap between different holdouts is allowed. The reported population SD describes split sensitivity, not a confidence interval. Seed 42 reproduces the earlier split.

For frozen transfer, the four baselines are fitted once using all eligible MG1655 source windows. Both target references are scored with unchanged fitted models and default decision rules, without target tuning or fitting. Exact full-length forward or reverse-complement matches anywhere in the circular source chromosome are counted. The nonmatching target subset provides a conservative sensitivity analysis; it does not eliminate homologs or approximate duplicates. Target prevalence and per-class mean GC are documented to contextualize differing precision and AP. No clinical or population-wide generalization claim is made.

Generated results: `results/real_genome/cross_reference_validation.json` and `results/real_genome/cross_reference_validation.png`. The pinned numerical/ML versions match the prior model comparison and robustness analyses.

### Measured validation results

Five fixed MG1655 grouped holdouts contained 53–73 intergenic test windows each. Seed 42 reproduced every archived protocol-v2 model metric. No exact strand-canonical training-window matches occurred in these five test partitions. Mean ± population SD (not confidence intervals):

| Model | Balanced accuracy | Intergenic recall | Intergenic precision | Intergenic AP |
| --- | ---: | ---: | ---: | ---: |
| Majority | 0.5000 ± 0.0000 | 0.0000 ± 0.0000 | 0.0000 ± 0.0000 | 0.0254 ± 0.0031 |
| GC logistic | 0.8874 ± 0.0095 | 0.8744 ± 0.0170 | 0.1868 ± 0.0215 | 0.4599 ± 0.0663 |
| 3-mer logistic | 0.9223 ± 0.0139 | 0.9086 ± 0.0247 | 0.2697 ± 0.0165 | 0.6033 ± 0.0345 |
| 3-mer RF | 0.7099 ± 0.0450 | 0.4291 ± 0.0901 | 0.5616 ± 0.1172 | 0.5512 ± 0.0961 |

The 3-mer logistic model was stronger on balanced accuracy across these fixed splits; the Random Forest had higher intergenic precision but higher split sensitivity and lower recall. The earlier RF balanced accuracy (0.7992) was the maximum over these five specified splits, illustrating the importance of repeated evaluation.

External reference composition and exact source overlap:

| Target | Eligible windows | Intergenic | Exact source matches | No-exact-match windows (intergenic) |
| --- | ---: | ---: | ---: | ---: |
| W3110 | 11,838 | 287 | 11,824 (99.88%) | 14 (2) |
| *B. subtilis* 168 | 10,422 | 157 | 0 | 10,422 (157) |

Metrics on all target windows, using only MG1655 training data:

| Model | W3110 balanced acc. | W3110 AP | *B. subtilis* balanced acc. | *B. subtilis* recall | *B. subtilis* precision | *B. subtilis* AP |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Majority | 0.5000 | 0.0242 | 0.5000 | 0.0000 | 0.0000 | 0.0151 |
| GC logistic | 0.8628 | 0.3088 | 0.6831 | 0.9873 | 0.0237 | 0.1791 |
| 3-mer logistic | 0.9147 | 0.5099 | 0.7282 | 0.9745 | 0.0280 | 0.2882 |
| 3-mer RF | 0.7330 | 0.6046 | 0.6401 | 0.3057 | 0.1543 | 0.1378 |

- W3110 shares 11,824 of 11,838 full-length windows with the source chromosome; its all-window score is not a genuinely independent sequence benchmark. The remaining 14 (only two intergenic) are reported transparently but are too few to support performance conclusions. A match anywhere in the source is a conservative overlap warning, not proof that the exact fragment was itself a training window.
- *B. subtilis* has no exact 300-base source matches. The 3-mer logistic balanced accuracy drops to 0.7282, despite intergenic recall of 0.9745. Precision is only 0.0280, reflecting many false positives in the target with 0.0151 minority prevalence. Its AP of 0.2882 is above the constant-score prevalence benchmark but far below its within-source mean AP (0.6033).
- The target also has lower per-class mean GC than MG1655; distribution shift is consistent with the observed transfer degradation, although this experiment does not establish a causal mechanism. External models were trained on all MG1655 windows, while grouped models train on roughly 80% of source blocks, so source/target scores are not an exactly paired estimate of transfer degradation.

The data support an exploratory claim about composition-based discrimination, split sensitivity and limited cross-reference transfer, not a general bacterial gene-finding model. Exact-match filtering does not exclude near matches or homologs. Further work needs homology-aware partitions and several genuinely distinct reference genomes, with model and threshold selection restricted to training/validation data.

The [successful validation workflow](https://github.com/e-kalinskov/dna-sequence-ml-bioinformatics/actions/runs/50626956969) produced the unmodified [published JSON](published/cross_reference_validation.json) (Python 3.11.18; pinned numpy 2.4.6, pandas 3.1.2 and scikit-learn 1.9.1). The downloaded artifact ZIP SHA-256 was verified (`540651a03e007f0ac5d36211f8b89b3ad7f621c1cabd2d64f9d5bbee83e473a5`). Independent local execution with the same numerical/ML versions and Python 3.12.16 reproduced all source hashes, input provenance, split results, and external metrics exactly. The published figure is regenerated from the exact published JSON with target sample-size labels:

```bash
python -m scripts.plot_validation --input results/published/cross_reference_validation.json \
    --output results/real_genome/cross_reference_validation.png
```
