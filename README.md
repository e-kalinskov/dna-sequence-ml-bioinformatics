# DNA Sequence Classification Using K-mer Frequency Features

A reproducible bioinformatics and machine learning demonstration of nucleotide
composition analysis and k-mer count features for classifying **synthetic**
DNA sequences.

> **Scope note:** The two labels in this project are `GC-rich` and `AT-rich`.
> They describe artificial sequence-generation settings. This project does
> **not** identify promoters, non-coding regions, regulatory elements, or
> biological function.

## Project overview

This repository contains a small end-to-end workflow for exploring how
sequence composition can be represented and classified computationally. It
generates random DNA strings from two deliberately different nucleotide
probability distributions, examines their GC-content distributions, converts
sequences into overlapping 3-mer count vectors, and evaluates a Random Forest
classifier on a held-out test split.

The experiment is intended to demonstrate a basic computational workflow. It
is not a validated genomic classifier and its performance should not be
interpreted as evidence of biological generalization.

## Research questions

- How does GC content differ between two synthetic sequence groups generated
  with different nucleotide probabilities?
- Can overlapping k-mer count features represent the compositional
  differences in these sequences?
- How does a Random Forest perform on a stratified held-out split of this
  controlled synthetic dataset?

## Dataset and experimental design

The notebook generates the dataset locally; no external biological dataset is
required.

| Property | Setting |
|---|---|
| Sequence groups | `GC-rich`, `AT-rich` |
| Sequences per group | 200 |
| Total sequences | 400 |
| Sequence length | 150 nucleotides |
| GC-rich probabilities | A=0.15, C=0.35, G=0.35, T=0.15 |
| AT-rich probabilities | A=0.35, C=0.15, G=0.15, T=0.35 |
| Random seed | 42 |
| Train/test split | 80% / 20%, stratified |

Each nucleotide is sampled independently from the corresponding probability
distribution. The labels are assigned by the generator and are not derived
from experimental annotations.

## Methodology

### 1. GC-content analysis

GC content is calculated as the fraction of canonical nucleotides that are G
or C:

\[
GC = \frac{N_G + N_C}{N_A + N_C + N_G + N_T}
\]

The implementation excludes ambiguous `N` symbols from the denominator. It
raises an error if a sequence contains no canonical A/C/G/T bases.

### 2. K-mer count features

A k-mer is a contiguous subsequence of length \(k\). For a sequence of length
\(L\), a sequence without ambiguous symbols contains \(L-k+1\) overlapping
k-mers.

For example:

```text
Sequence: ATGCGT
3-mers:   ATG, TGC, GCG, CGT
```

The notebook uses `CountVectorizer` with a custom tokenizer to convert each
sequence into a vector of 3-mer occurrence counts. Windows containing `N` are
skipped by the feature utility.

### 3. Classification

A scikit-learn `Pipeline` combines:

1. `CountVectorizer` for 3-mer count features.
2. `RandomForestClassifier` with 100 trees and a fixed random seed.

The raw sequences are split into training and test sets **before** fitting
the vectorizer. Because vectorization is part of the pipeline, the k-mer
vocabulary is learned from the training partition only.

### 4. Evaluation

The notebook reports accuracy, precision, recall, F1-score, and a confusion
matrix for the held-out test set.

## Results

With the current fixed configuration and random seed, the notebook reports:

| Metric | Test result |
|---|---:|
| Accuracy | 1.000 |
| Precision (AT-rich) | 1.000 |
| Recall (AT-rich) | 1.000 |
| F1-score (AT-rich) | 1.000 |
| Precision (GC-rich) | 1.000 |
| Recall (GC-rich) | 1.000 |
| F1-score (GC-rich) | 1.000 |

The test partition contains 80 sequences (40 per class). These results show
that the two intentionally separated synthetic composition distributions
are readily distinguishable in this experiment. They do **not** demonstrate
that the model can identify biological promoters or classify real genomic
regions.

### Visualizations

**GC-content distribution**

![GC-content distribution](gc_distribution.png)

**Confusion matrix**

![Confusion matrix](confusion_matrix.png)

## Repository structure

```text
dna-sequence-ml-bioinformatics/
├── src/
│   └── features.py
├── tests/
│   └── test_features.py
├── dna_analysis.ipynb
├── gc_distribution.png
├── confusion_matrix.png
├── requirements.txt
├── README.md
└── .gitignore
```

## Installation

Python 3.10 or newer is recommended.

```bash
git clone https://github.com/e-kalinskov/dna-sequence-ml-bioinformatics.git
cd dna-sequence-ml-bioinformatics

python -m venv .venv
```

Activate the virtual environment:

**Windows (PowerShell):**

```powershell
.venv\Scripts\Activate.ps1
```

**Linux / macOS:**

```bash
source .venv/bin/activate
```

Install dependencies:

```bash
python -m pip install --upgrade pip
pip install -r requirements.txt
```

## Run the analysis

Launch Jupyter from the repository root:

```bash
jupyter notebook dna_analysis.ipynb
```

Run all cells from top to bottom. The notebook regenerates the two PNG
visualizations in the repository root.

## Run the tests

The feature utility tests use Python's standard `unittest` framework:

```bash
python -m unittest discover -s tests -v
```

## Technical stack

- **Python** — implementation language
- **NumPy** — reproducible synthetic sequence generation
- **Pandas** — dataset organization and summary statistics
- **Matplotlib** — visualizations
- **scikit-learn** — k-mer vectorization, train/test splitting, Random Forest,
  and evaluation
- **Jupyter Notebook** — interactive and reproducible analysis

## Limitations

- **Synthetic data only:** Sequences are generated from predefined nucleotide
  probabilities and are not sampled from real genomes.
- **Composition-driven labels:** The labels encode the generator settings;
  they are not biological annotations.
- **Simplified sequence model:** The experiment does not model genomic
  context, transcription-factor binding, regulatory motifs, or other
  biological mechanisms.
- **Limited evaluation:** A single stratified train/test split is reported.
  Repeated splits, cross-validation, uncertainty estimates, and independent
  external validation have not been performed.
- **No biological generalization claim:** Perfect performance on this
  controlled task cannot be extrapolated to promoter recognition or
  classification of real genomic regions.

## Future work

Possible extensions include:

- Compare k-mer counts with a GC-content-only baseline.
- Evaluate multiple k values using a pre-defined validation strategy.
- Repeat evaluation across several random seeds and report variability.
- Test on public genomic datasets with reliable biological annotations.
- Use split strategies that keep related genomic regions or chromosomes
  separate between training and testing.
- Compare model performance with biologically meaningful baselines and
  sequence-analysis methods.

## Author

**Elisei Kalinskov**  
GitHub: [@e-kalinskov](https://github.com/e-kalinskov)

---

*An independent educational project exploring basic machine learning methods
for computational DNA sequence analysis.*
