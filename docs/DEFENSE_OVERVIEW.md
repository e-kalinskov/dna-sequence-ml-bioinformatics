# Defense and walkthrough

Use the measured archive and the [research report](RESEARCH_REPORT.md). Explain the work in your own words, including assistance used and the portions you personally verified. Do not present the original synthetic notebook as a gene predictor.

## Suggested 8-slide structure

1. Research question: can local composition distinguish annotated CDS and intergenic windows, and does it transfer?
2. Biology: double-stranded DNA, CDS vs gene vs intergenic region; FASTA bases vs GFF3 coordinates; illustrative 300-base window and 90% purity rule.
3. Synthetic sanity check: 400 generated sequences, 80 test, 100% accuracy; built-in GC separation, not validation.
4. Real-data protocol: RefSeq accession, 37/10 blocks, 9,072/2,437 windows; no shared block, minority 56. Canonical 3-mer -> count vector -> train-only pipeline.
5. Model comparison: majority accuracy 97.70% yet no minority recall; 3-mer logistic vs RF confusion matrices and precision/recall trade-off.
6. Robustness: matched random substitutions, five repetitions, training-only augmentation, strand control; discuss 10% result and limited improvement.
7. Validation: repeated grouped splits; W3110 exact overlap 99.88%; B. subtilis transfer with 2.80% precision. State limitations.
8. Engineering: reproducibility, source/data hashes, CI/tests, defensive scanner scope; conclusion and future-work boundary.

## Live demonstration (no retraining required for the defense)

- Open `dna_analysis.ipynb` and explain the generative probabilities and split.
- Open `src/real_genome.py`, locate coordinate conversion, window label and grouping; show `src/evaluation.py` and explain which objects fit on train only.
- Open `results/published/ecoli_k12_model_comparison.json`: read the confusion matrix and calculate minority precision and recall.
- Open the three published plots. Explain one limitation from each.
- Run `python -m pytest tests security/tests -q`; optionally run the reproduction commands with network and matching inputs.

## Defense questions

- Why isn't 98% accuracy enough? Majority predicts almost every window correctly while missing all rare intergenic windows.
- Why canonical k-mers? Identical representation of a sequence and its reverse complement; loses orientation and frame.
- Why use groups? Reduce local correlation/leakage; not independent genomes or homology-safe.
- Why not call this gene finding? Labels are purity-screened annotated windows, not gene boundaries, reading frames or all functional elements.
- Why W3110 is weak evidence? 99.88% exact source matches. B. subtilis is a harder but still single-species example.
- Why not tune threshold? The exploratory holdout is not an independent tuning set. Freeze current comparison.
- What is the security contribution? Basic defensive format/path checks, secret heuristics, dependency/static checks, data integrity and controlled model stability; not full security assurance.
