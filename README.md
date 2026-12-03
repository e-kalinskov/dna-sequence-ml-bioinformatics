# DNA Sequence Classification Using K-mer Frequency Features

A bioinformatics and machine learning project exploring DNA sequence composition, GC content, and k-mer-based feature extraction for binary classification of synthetic DNA sequences.

## Project Overview

This project explores the application of machine learning techniques to DNA sequence analysis. It implements a computational pipeline that examines nucleotide composition, extracts sequence-based features, and uses a Random Forest classifier to distinguish between two groups of artificially generated DNA sequences.

The experimental dataset consists of synthetic sequences representing two compositional categories:

- **GC-rich sequences** — sequences with a relatively high proportion of guanine (G) and cytosine (C) nucleotides.
- **AT-rich sequences** — sequences with a relatively high proportion of adenine (A) and thymine (T) nucleotides.

The primary objective is to investigate how nucleotide composition and short subsequence patterns can be represented as machine learning features and used in a classification task.

**Important:** This is a methodological demonstration using synthetic DNA sequences. The model does not identify biological promoters, regulatory elements, or functional genomic regions.

## Research Objectives

The project focuses on several aspects of computational DNA analysis:

1. Exploring nucleotide composition as a measurable characteristic of DNA sequences.
2. Calculating GC content to examine compositional differences between sequence groups.
3. Extracting overlapping k-mers as sequence-derived features.
4. Applying supervised machine learning to a binary classification problem.
5. Evaluating classification performance using standard machine learning metrics.

## Methodology

### 1. GC Content Analysis

GC content represents the proportion of guanine and cytosine nucleotides within a DNA sequence.

It is calculated as:

\[
GC\ Content = \frac{N_G + N_C}{N_A + N_T + N_G + N_C}
\]

where:

- \(N_A\) — number of adenine nucleotides;
- \(N_T\) — number of thymine nucleotides;
- \(N_G\) — number of guanine nucleotides;
- \(N_C\) — number of cytosine nucleotides.

GC content is used to characterize nucleotide composition and examine differences between the synthetic sequence groups.

### 2. K-mer Feature Extraction

A k-mer is a contiguous subsequence of DNA consisting of exactly \(k\) nucleotides.

For a sequence of length \(L\), the number of overlapping k-mers is:

\[
N_{\text{k-mers}} = L-k+1
\]

For example, a DNA sequence can be decomposed into overlapping 3-mers:

```text
Sequence:  ATGCGT
3-mers:    ATG, TGC, GCG, CGT
```

The project uses k-mer extraction to represent local nucleotide patterns and provide sequence-derived information for subsequent machine learning analysis.

### 3. Machine Learning Classification

A Random Forest classifier is used to perform binary classification of the synthetic DNA sequences.

Random Forest is an ensemble learning method that combines predictions from multiple decision trees.

The current experimental configuration uses 100 decision trees.

The classification pipeline includes:

1. Preparing the sequence-derived features.
2. Splitting the dataset into training and testing subsets.
3. Training the Random Forest classifier.
4. Generating predictions for the test subset.
5. Evaluating the results using classification metrics.

### 4. Model Evaluation

The following metrics are used to assess classification performance:

- **Accuracy** — proportion of correctly classified samples.
- **Precision** — proportion of correct positive predictions among all positive predictions.
- **Recall** — proportion of actual positive samples correctly identified.
- **F1-score** — harmonic mean of precision and recall.

A confusion matrix is also generated to visualize classification outcomes.

## Experimental Results

In the current synthetic-data experiment, the Random Forest classifier achieved the following reported results:

| Metric | Reported result |
|---|---:|
| Accuracy | 1.00 |
| Precision | 1.00 |
| Recall | 1.00 |
| F1-score | 1.00 |

These results demonstrate that the two artificially generated sequence groups are distinguishable under the experimental conditions.

The perfect classification performance should be interpreted within the context of the synthetic dataset. It does not establish that the same model can accurately distinguish biological DNA regions or identify promoters in real genomic data.

### Visualizations

The repository includes visual outputs from the experiment:

**GC Content Distribution**

![GC Content Distribution](gc_distribution.png)

**Classification Confusion Matrix**

![Confusion Matrix](confusion_matrix.png)

## Repository Structure

```text
dna-sequence-ml-bioinformatics/
│
├── src/
│   └── features.py
│
├── dna_analysis.ipynb
├── gc_distribution.png
├── confusion_matrix.png
├── README.md
└── .gitignore
```

### Main Components

- `src/features.py` — Python functions for GC content calculation and k-mer extraction.
- `dna_analysis.ipynb` — Jupyter Notebook containing exploratory analysis, feature preparation, model training, and evaluation.
- `gc_distribution.png` — visualization of GC content distribution.
- `confusion_matrix.png` — visualization of classification results.

## Installation and Setup

### Requirements

The project uses Python and the following libraries:

- NumPy
- Pandas
- Matplotlib
- Seaborn
- Scikit-learn
- Jupyter Notebook

### 1. Clone the repository

```bash
git clone https://github.com/e-kalinskov/dna-sequence-ml-bioinformatics.git

cd dna-sequence-ml-bioinformatics
```

### 2. Create a virtual environment

```bash
python -m venv .venv
```

Activate the environment:

**Windows:**

```bash
.venv\Scripts\activate
```

**Linux / macOS:**

```bash
source .venv/bin/activate
```

### 3. Install dependencies

```bash
pip install numpy pandas matplotlib seaborn scikit-learn jupyter
```

### 4. Launch the notebook

```bash
jupyter notebook dna_analysis.ipynb
```

Run the notebook cells sequentially to reproduce the analysis.

## Technical Stack

| Technology | Application |
|---|---|
| Python | Main programming language |
| NumPy | Numerical operations |
| Pandas | Data manipulation |
| Matplotlib | Data visualization |
| Seaborn | Statistical visualization |
| Scikit-learn | Machine learning and model evaluation |
| Jupyter Notebook | Interactive experimentation |

## Limitations

The current implementation is an introductory computational experiment and has several limitations:

1. **Synthetic dataset:** The experiment uses artificially generated DNA sequences rather than experimentally validated genomic data.
2. **Simplified classification task:** The model distinguishes GC-rich and AT-rich sequence groups, not biological promoters and non-functional genomic regions.
3. **Limited biological context:** The current feature representation does not incorporate genomic annotations, transcription factor binding sites, or regulatory context.
4. **Generalization:** Performance on synthetic data cannot be directly extrapolated to real genomic datasets.
5. **Experimental validation:** Further evaluation on independent, biologically annotated datasets is required before drawing conclusions about real-world genomic classification.

## Future Work

Potential directions for extending the project include:

- Evaluating the approach on publicly available genomic datasets.
- Investigating k-mer frequency distributions across different genomic regions.
- Comparing Random Forest with other classification algorithms.
- Assessing model generalization using independent test datasets.
- Exploring biologically meaningful sequence features and regulatory annotations.
- Investigating the reproducibility and reliability of machine learning approaches in bioinformatics.

## Author

**Elisei Kalinskov**

GitHub: [@e-kalinskov](https://github.com/e-kalinskov)

---

*This project is an independent educational and experimental exploration of machine learning methods for computational DNA sequence analysis.*
