# DNA Sequence ML & Security

An evolving computational-biology project combining DNA sequence machine learning, experiments on public genomic data, and defensive security testing of the data/model/software pipeline.

## Project scope

This repository is being developed as one integrated project with three connected tracks:

1. **Bioinformatics & ML** — the original synthetic DNA classification baseline (GC-rich vs AT-rich) and subsequent analysis of real, annotated genomic sequences.
2. **AI security & robustness** — controlled adversarial testing, input validation, data/model integrity checks, and evaluation of how perturbations affect model behavior.
3. **Software & supply-chain security** — dependency and source scanning, automated tests, and GitHub Actions.

## Existing baseline (preserved)

The original experiment remains available in `dna_analysis.ipynb`. It generates 400 synthetic sequences (200 per class; length 150), extracts overlapping 3-mer count features, and evaluates a Random Forest classifier using a stratified holdout split.

The baseline's labels encode the synthetic generation probabilities. They are **not biological annotations** and its reported performance must not be interpreted as promoter prediction or biological generalization. See the notebook and the detailed methodology in this README's history for the original experiment.

The reusable feature functions remain in `src/features.py`, with tests in `tests/test_features.py`.

## Unified repository layout

```text
.
├── dna_analysis.ipynb          # preserved original synthetic baseline
├── src/
│   ├── features.py              # original DNA feature functions
│   └── modeling.py              # reusable baseline model factory
├── tests/                       # unit tests
├── data/
│   ├── synthetic/               # generated data; large files are not committed
│   └── real_genome/              # public reference data; see provenance guide
├── notebooks/
│   ├── README.md
│   └── 02_real_genome_experiment.ipynb (planned)
├── models/README.md             # model artifact policy
├── security/
│   ├── scanners/                # defensive input and repository checks
│   ├── scripts/                 # audit entry points
│   ├── tests/
│   ├── docs/                    # threat model and scope
│   ├── config/
│   └── reports/                 # generated reports; do not commit secrets
└── .github/workflows/           # automated security checks
```

## Real biological data experiment

The first real-data study uses the *Escherichia coli* K-12 MG1655 reference genome from NCBI RefSeq (assembly accession `GCF_000005845.2`). The study will use the matching genomic FASTA and GFF3 annotation.

Implemented protocol:

1. Download the reference FASTA and GFF3 annotation from the same assembly release and record source URLs, retrieval date, accession/version, and SHA-256 checksums.
2. Parse CDS features and gene boundaries from GFF3; define intergenic regions as sequence outside the union of annotated gene intervals (not merely outside CDS).
3. Resolve overlapping annotations and define a non-overlapping window policy before sampling.
4. Extract fixed-length sequence windows and k-mer/GC features. Record strand handling and boundary policy.
5. Split by genomic blocks so overlapping or neighboring windows cannot leak across train/test partitions. Verify that every split/fold contains both classes.
6. Compare the original Random Forest baseline with simple baselines; report class balance, confusion matrix, precision, recall, F1, ROC-AUC where defined, and uncertainty across repeated/grouped evaluation.
7. Treat validation on another *E. coli* strain or assembly as a separate external-generalization experiment.

The implementation is available in `src/real_genome.py` and `scripts/run_real_genome_experiment.py`. It downloads the reference files, records SHA-256 checksums, constructs non-overlapping high-purity windows, and evaluates a k-mer Random Forest using genomic-block holdout. **The experiment has not yet been run against the downloaded reference in this repository; no real-data performance numbers are claimed.** Synthetic and real-data results must be reported separately.

## AI and software security

The `security/` module provides defensive checks for:
- path traversal and unsafe file path handling;
- basic FASTA/GFF3 input validation;
- accidental secret-like strings in tracked text files (heuristic only);
- Python code and dependency scanning;
- unit tests and automated GitHub Actions.

The next model-security stage will add controlled mutation/perturbation experiments, data integrity checks, and model artifact provenance. These tests are for this repository and controlled datasets only.

## Setup

Python 3.10+ is recommended.

```bash
python -m venv .venv
# Windows PowerShell: .venv\Scripts\Activate.ps1
# Linux/macOS: source .venv/bin/activate
python -m pip install --upgrade pip
pip install -r requirements.txt
python -m unittest discover -s tests -v
```

Security tools are optional locally:

```bash
pip install -r security/requirements-security.txt
python -m pytest security/tests -q
python security/scripts/run_audit.py
```

## Data and artifact policy

Do not commit large downloaded genomes, private data, credentials, or unreviewed model binaries. Store provenance metadata and checksums; use documented download scripts or official source links. Generated reports may contain sensitive path information, so inspect them before publishing.

## Limitations

- The current trained classifier is a controlled synthetic-data baseline, not a validated biological model.
- The real-genome pipeline is implemented but awaits its first full data run and independent-strain validation. The adversarial robustness study remains planned.
- Heuristic secret scanning and static analysis do not prove that software is secure.
- Model feature importance is predictive association, not proof of biological mechanism.

## Research direction

The long-term objective is to study not only whether machine-learning methods can distinguish sequence classes, but also whether their results are reproducible, biologically meaningful, robust to controlled perturbations, and supported by a secure software/data pipeline.
