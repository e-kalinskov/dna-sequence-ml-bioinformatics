# DNA Sequence Classification and Pipeline Security

A computational biology project exploring sequence-composition classifiers, the limits of evaluation on a single reference genome, and defensive checks for a reproducible data and software pipeline.

## Frozen v1.0 checkpoint (20 December 2026)

**Start here:** [research report](docs/RESEARCH_REPORT.md) · [defense walkthrough](docs/DEFENSE_OVERVIEW.md) · [release notes](RELEASE_NOTES.md) · [measured artifacts](results/published/) · [data provenance](data/real_genome/README.md).

The implementation and measured evidence are frozen; new models or experiments belong to a separate future study. The original synthetic notebook and archived first run are preserved.

Quick reproducibility (Python 3.11, from repository root):

```bash
python -m venv .venv
source .venv/bin/activate  # Windows: .venv\Scripts\activate
python -m pip install -r requirements-robustness.txt -r security/requirements-security.txt
python -m pytest tests security/tests -q
(cd results/published && sha256sum -c SHA256SUMS)
python -m scripts.run_real_genome_experiment
python -m scripts.plot_comparison
python -m scripts.run_robustness_experiment
python -m scripts.plot_robustness
python -m scripts.run_validation_experiment
python -m scripts.plot_validation
```

The full experiments require network access to NCBI on first run; matching compressed inputs can be cached. Local runs generate new reports in `results/real_genome/` without replacing the archive. Result checksums verify the archived bytes, not independent biological validity. For the original synthetic demonstration open `dna_analysis.ipynb` in Jupyter or Colab.

## Research question

Can short DNA sequence windows be distinguished by their nucleotide composition? How much does evaluation change when biological annotations, class imbalance and genomic proximity are taken into account?

The project has two experiments:

- **Synthetic sequences:** GC-rich versus AT-rich sequences generated from known nucleotide probabilities. This is a controlled demonstration, not a biological prediction task.
- **Real reference genome:** annotated coding-sequence (CDS) versus high-purity intergenic windows from the *Escherichia coli* K-12 MG1655 reference genome. The evaluation uses separate genomic blocks rather than a random window split.

## First real-genome result

The initial experiment was executed in Google Colab on 20 December 2026 using NCBI RefSeq assembly `GCF_000005845.2`, chromosome `NC_000913.3`. It retained 11,502 non-overlapping 300-base windows (11,242 CDS and 260 intergenic). Training and test sets contained 37 and 10 genomic blocks, respectively.

| Metric | Always predict CDS | Random Forest (3-mers) |
| --- | ---: | ---: |
| Accuracy | 97.74% | 98.15% |
| Balanced accuracy | 50.00% | 64.42% |
| Intergenic recall | 0.00% | 29.09% |
| Intergenic F1 | 0.000 | 0.416 |

The majority-class benchmark is calculated from the archived test-set class counts; the Random Forest values are from the actual run. The model found 16 of 55 intergenic windows, despite high overall accuracy. The result illustrates why accuracy is misleading for this imbalanced task. ROC-AUC for CDS was 0.9795, but a high ranking metric does not ensure high minority-class recall at the default decision threshold.

See the [initial experiment report](results/README.md) and [original JSON output](results/published/ecoli_k12_grouped_baseline.json).

## Follow-up comparison (protocol v2)

Four fixed models are evaluated on the same within-chromosome block split:

| Model | Input |
| --- | --- |
| Most frequent class | None (constant prediction) |
| Balanced logistic regression | GC fraction |
| Balanced logistic regression | Canonical 3-mer counts |
| Balanced Random Forest (300 trees) | Canonical 3-mer counts |

The follow-up reports balanced accuracy, macro F1, intergenic precision, recall and F1, average precision, ROC-AUC and confusion matrices. The vectorizers and scalers are fitted only on training windows. Default decision thresholds are used; the comparison is exploratory because the initial holdout result has already been inspected.

Protocol v2 also corrects the inclusive 90% intergenic purity cutoff. The corrected protocol retained seven additional intergenic windows, of which one was in the test set. The archived v1 result is not overwritten.

### Measured comparison

The [GitHub Actions run](https://github.com/e-kalinskov/dna-sequence-ml-bioinformatics/actions/runs/50624835451) completed successfully on 20 December 2026. All four models used 9,072 training windows and 2,437 test windows (56 intergenic).

| Model | Accuracy | Balanced accuracy | Intergenic recall | Intergenic precision | Intergenic AP |
| --- | ---: | ---: | ---: | ---: | ---: |
| Majority | 97.70% | 50.00% | 0.00% | 0.00% | 0.023 |
| GC logistic | 90.56% | 89.94% | 89.29% | 18.25% | 0.383 |
| 3-mer logistic | 94.17% | 93.53% | 92.86% | 27.37% | 0.645 |
| 3-mer Random Forest | 98.24% | 79.92% | 60.71% | 61.82% | 0.632 |

![Measured model comparison](results/published/model_comparison.png)

The 3-mer logistic model had the highest balanced accuracy and intergenic recall on this split. It identified 52 of 56 intergenic windows, but misclassified 138 CDS windows as intergenic. The Random Forest identified 34 intergenic windows and produced only 21 false positives; it had the highest intergenic F1 (0.613). The GC-only model already achieved substantial minority recall, while the improvement in average precision from 0.383 to 0.645 suggests additional predictive signal in 3-mer composition on this reference.

These results describe a precision–recall trade-off rather than a universal model ranking. See the [complete comparison report](results/published/ecoli_k12_model_comparison.json) and [interpretation](results/README.md).

## Controlled sequence-noise robustness

A third, exploratory experiment tests prediction stability rather than biological function. It uses the protocol-v2 reference inputs and genomic-block split, fits the same four models on clean training windows, and evaluates uniformly random, distinct-position base substitutions on held-out 300 bp windows. Five realizations are evaluated at each nonzero level (1, 3, 6, 15 and 30 substitutions); each model sees the same perturbed windows. Reverse-complement invariance serves as an independent representation control.

A fixed 3-mer logistic-regression variant adds one noisy copy of every training window (three substitutions) to test training-only noise augmentation. Reference annotations are retained for these computational stress tests; mutations are not validated as biologically label-preserving. No test-set tuning, targeted optimization or worst-case adversarial guarantee is claimed.

```bash
python -m pip install -r requirements-robustness.txt
python -m scripts.run_robustness_experiment
python -m scripts.plot_robustness
```

The report contains clean and noisy metrics, overall and class-specific prediction flip rates, false-positive/false-negative counts, trial-level seeds and confusion matrices, and mean/SD summaries. It records split membership, input and source hashes, and the environment. The workflow uploads the measured JSON and figure; see [robustness protocol](results/README.md#controlled-sequence-noise-robustness).

### Measured robustness results

The [GitHub Actions run](https://github.com/e-kalinskov/dna-sequence-ml-bioinformatics/actions/runs/50626021512) reproduced the protocol-v2 clean confusion matrices using the pinned numerical/ML versions. The holdout comprised 2,437 windows, only 56 intergenic. At 10% random substitutions, the mean balanced accuracy of 3-mer logistic regression fell from 93.53% to 89.60%; Random Forest fell from 79.92% to 71.96%. However, 3-mer logistic intergenic precision fell from 27.37% to 12.82%, and Random Forest retained higher precision (60.04%) at 10% noise. The training-only augmentation changed 10%-noise balanced accuracy from 89.60% to 89.63%, with no clear practical improvement on this holdout.

![Measured sequence-noise robustness](results/published/noise_robustness.png)

The forest's overall prediction flip rate was only 1.26% at 10% noise, versus 24.64% for intergenic windows. This highlights why aggregate stability can hide minority-class vulnerability. All five models had zero reverse-complement prediction flips and zero maximum intergenic-score difference on the tested windows. See the [archived measured JSON](results/published/ecoli_k12_noise_robustness.json) and [detailed results](results/README.md#measured-robustness-results).

## Repeated grouped validation and frozen model transfer

The validation follow-up evaluates the same four fixed baselines on five predetermined MG1655 genomic-block holdouts (seeds 42–46), reporting mean, population SD and range. Seed 42 preserves protocol v2. These are overlapping holdouts, not independent samples or formal confidence intervals.

Models are then fitted once to all eligible MG1655 source windows and applied without fitting or threshold tuning to two held-out NCBI RefSeq chromosomes: another K-12 reference (*E. coli* W3110, `GCF_000010245.2`, `NC_007779.1`) and a different model bacterial species (*Bacillus subtilis* 168, `GCF_000009045.1`, `NC_000964.3`). We report all target windows and a conservative sensitivity subset excluding any exact 300-base match anywhere on either strand of the circular MG1655 reference. Near matches and homologs can remain; separate assemblies do not imply statistically independent sequences.

```bash
python -m pip install -r requirements-robustness.txt
python -m scripts.run_validation_experiment
python -m scripts.plot_validation
```

The report records source and input hashes, class composition, test-block membership, per-split metrics, exact-match counts and external metrics. See the [validation protocol](results/README.md#repeated-grouped-and-cross-reference-validation) and [input provenance](data/real_genome/README.md#additional-reference-assemblies).

### Measured validation results

On the five MG1655 grouped holdouts, 3-mer logistic regression had mean balanced accuracy 92.23% (SD 1.39 percentage points), compared with 88.74% (SD 0.95 pp) for GC logistic and 70.99% (SD 4.50 pp) for Random Forest. The original seed-42 comparison reproduced all its metrics. The forest's seed-42 balanced accuracy was the highest of these five splits.

| Model | MG1655 mean balanced acc. | W3110 balanced acc. | *B. subtilis* balanced acc. | *B. subtilis* intergenic AP |
| --- | ---: | ---: | ---: | ---: |
| Majority | 50.00% | 50.00% | 50.00% | 0.0151 |
| GC logistic | 88.74% | 86.28% | 68.31% | 0.1791 |
| 3-mer logistic | 92.23% | 91.47% | 72.82% | 0.2882 |
| 3-mer Random Forest | 70.99% | 73.30% | 64.01% | 0.1378 |

![Measured cross-reference validation](results/published/cross_reference_validation.png)

W3110 shares 11,824 of 11,838 eligible windows (99.88%) with the source chromosome; only 14 windows (two intergenic) had no exact source match, too few for reliable subset conclusions. *B. subtilis* has no exact 300-base source matches among 10,422 eligible windows. 3-mer logistic retains high intergenic recall (97.45%) but only 2.80% precision, so high recall does not establish practical generalization. Its average precision exceeds the target minority prevalence (1.51%) but falls relative to within-source evaluation.

The [archived measured JSON](results/published/cross_reference_validation.json) and [full interpretation](results/README.md#measured-validation-results) document these limitations. Exact-match filtering does not exclude near matches and homologs.

## Data and evaluation

- The matched genomic FASTA and GFF3 are downloaded from NCBI RefSeq; checksums must match the archived inputs.
- A window is labelled CDS if at least 90% overlaps annotated CDS. It is labelled intergenic if at least 90% lies outside the union of annotated gene and pseudogene intervals. Other or ambiguous windows are excluded.
- Windows are non-overlapping, 300 bp long and contained within 100 kb genomic blocks. Whole blocks are assigned to either training or test. This reduces local leakage but does not guarantee independent sequences across blocks.
- Reverse-complement canonicalization maps each 3-mer and its reverse complement to the same feature. The representation is independent of reference-strand orientation.

More detail: [data provenance and windowing](data/real_genome/README.md).

## Reproduce the experiments

Use Python 3.11 for an environment consistent with the automated checks.

```bash
python -m venv .venv
# Activate the virtual environment before installing dependencies.
python -m pip install -r requirements.txt
python -m scripts.run_real_genome_experiment
```

The analysis downloads the reference inputs and generates `results/real_genome/ecoli_k12_model_comparison.json`. The report records checksums, split membership, checkout revision, package versions and model performance. Downloaded genomes and temporary results are not tracked.

- [Synthetic experiment notebook](dna_analysis.ipynb)
- [Real-genome Colab notebook](notebooks/02_real_genome_experiment.ipynb)
- [Open the real-genome notebook in Colab](https://colab.research.google.com/github/e-kalinskov/dna-sequence-ml-bioinformatics/blob/integration/unified-bioinformatics-security/notebooks/02_real_genome_experiment.ipynb)

## Defensive security and reproducibility

The security module contains basic FASTA/GFF3 validation, safe path handling, heuristic secret scanning, unit tests and static/dependency analysis. The experiment runner independently checks input bytes against the SHA-256 values recorded during the initial run and stops on a mismatch. These hashes are a local reproducibility reference, not a signed NCBI manifest.

```bash
python -m pip install -r security/requirements-security.txt
python -m pytest tests security/tests -q
python security/scripts/run_audit.py
```

The repository's GitHub Actions run software quality checks and create downloadable real-genome evaluation artifacts. See [security scope](security/README.md) and the [threat model](security/docs/threat_model.md).

## Repository layout

```text
dna_analysis.ipynb          # original synthetic experiment
src/                        # features, windowing and comparison models
scripts/                    # real-genome experiment runner
notebooks/                  # Colab entry point
data/real_genome/           # source and sampling documentation
results/published/          # archived result from the actual first run
security/                   # defensive checks and threat model
tests/                      # offline unit tests
.github/workflows/          # automated checks and experiment
```

## Limitations and next steps

The real-data task concerns high-purity windows on a single reference chromosome. It is not gene finding, promoter detection, clinical prediction or a demonstration of generalization to other strains. The initial and follow-up evaluations contain only 55 and 56 intergenic test windows, respectively. A single block split cannot establish uncertainty across genomic regions. Repeated grouped and cross-reference evaluation are reported above; further work requires homology-aware splits and broader independent reference coverage. Static analysis and input validation do not prove that the pipeline is secure.

