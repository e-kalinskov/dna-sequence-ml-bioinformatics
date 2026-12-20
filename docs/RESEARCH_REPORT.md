# Research report — frozen v1.0, 20 December 2026

**Question.** How informative are simple sequence-composition features for separating high-purity annotated coding-sequence (CDS) and intergenic windows in a bacterial reference, and how robust are the resulting classifications to split choice, controlled noise and reference transfer?

**Scope.** Exploratory computational biology, not a gene annotation tool, a clinical application or a peer-reviewed result. The original notebook is a synthetic composition demonstration, retained unchanged. Its 400 independent random sequences (200/class, 150 bases) use GC probabilities 0.70 or 0.30; the stratified test contains 80 sequences and the 100-tree Random Forest correctly classifies all 80. This is expected separation of generated distributions, not biological evidence.

## Methods and provenance

- Source: NCBI RefSeq MG1655 assembly GCF_000005845.2, chromosome NC_000913.3, matched FASTA/GFF3. See [data provenance](../data/real_genome/README.md) for URLs and digests.
- Convert inclusive 1-based annotations to 0-based half-open intervals; union CDS and gene/pseudogene intervals separately. Non-overlapping 300 bp windows within 100 kb blocks; retain A/C/G/T only. CDS label requires ≥90% CDS overlap; intergenic requires ≥90% outside gene/pseudogene union. Exclude ambiguous and mixed windows. Labels are annotation-derived, not functional ground truth.
- Frozen v2: 11,509 eligible windows (11,242 CDS, 267 intergenic). Train 9,072 (37 blocks; 211 intergenic), test 2,437 (10 disjoint blocks; 56 intergenic). Seed 42. The archived v1 used an exclusive edge case and retained seven fewer intergenic windows; keep it separate.
- Compare majority, balanced GC-only logistic, balanced canonical overlapping 3-mer logistic, and balanced canonical 3-mer RF (300 trees). Map each k-mer and its reverse complement to the same token; fit vocabulary, scaling and classifiers on training only. Positive class: intergenic. Default decision rule; no threshold optimization.
- Five fixed nonzero noise levels (1, 3, 6, 15, 30 substitutions per 300 bases), five random realizations each, paired across models. Train-only augmentation adds one three-substitution copy of every training window. Reverse-complement control. Labels are inherited for a computational stress test, not verified biologically unchanged.
- Repeat grouped holdout at seeds 42–46. Fit frozen transfer models once on all eligible MG1655 windows and test W3110 (NC_007779.1) and B. subtilis 168 (NC_000964.3) without target fitting. Check exact matches anywhere along either strand of circular source reference; not a homology filter.

## Main measured results

| Model | v2 balanced accuracy | v2 intergenic precision | v2 intergenic recall | mean balanced accuracy (5 splits) | B. subtilis balanced accuracy |
|---|---:|---:|---:|---:|---:|
| Majority | 50.00% | 0.00% | 0.00% | 50.00% | 50.00% |
| GC logistic | 89.94% | 18.25% | 89.29% | 88.74% | 68.31% |
| 3-mer logistic | 93.53% | 27.37% | 92.86% | 92.23% | 72.82% |
| 3-mer RF | 79.92% | 61.82% | 60.71% | 70.99% | 64.01% |

Majority accuracy is 97.70% on the v2 split, despite zero minority recall. 3-mer logistic identifies 52/56 intergenic windows (138 false positives); RF identifies 34/56 (21 false positives). The logistic model has higher balanced accuracy, RF higher intergenic F1 (0.613 vs 0.423). Intergenic average precision is 0.645 and 0.632 respectively, versus 0.023 for majority.

At 10% random substitutions, 3-mer logistic balanced accuracy declines to 89.60%, precision to 12.82%; RF declines to 71.96% balanced accuracy. RF flips 1.26% of all predictions versus 24.64% of intergenic predictions. Augmented logistic reaches 89.63% balanced accuracy, no clear practical improvement. All five representations/models pass the tested reverse-complement control. Noise SD describes draws, not biological uncertainty.

Across repeated source splits, logistic 3-mer balanced accuracy is 92.23% ±1.39 pp (population SD), GC 88.74% ±0.95 pp, RF 70.99% ±4.50 pp. These overlapping holdouts are not independent confidence intervals. Transfer to W3110 yields 91.47% for 3-mer logistic, but 11,824/11,838 target windows have exact source matches; only 14 unmatched windows (2 intergenic). B. subtilis has zero exact matches among 10,422 eligible windows; logistic recalls 153/157 intergenic windows but produces 5,318 false positives (2.80% precision, AP 0.2882 vs prevalence 0.0151). This is evidence of a domain-transfer limitation, not universal prediction.

## Reproduce and inspect

Use the [README](../README.md) commands and pinned numerical/ML dependencies. Read the [detailed results](../results/README.md), archive JSON and plots; verify archived-file SHA-256 using the manifest in `results/published`. Four workflows passed for research commit `1d0d3c02069ecf0e1c83eeda86af1cbc26f37ea6`: [real genome](https://github.com/e-kalinskov/dna-sequence-ml-bioinformatics/actions/runs/50627523537), [noise](https://github.com/e-kalinskov/dna-sequence-ml-bioinformatics/actions/runs/50627523447), [validation](https://github.com/e-kalinskov/dna-sequence-ml-bioinformatics/actions/runs/50627523506), [quality/security](https://github.com/e-kalinskov/dna-sequence-ml-bioinformatics/actions/runs/50627523482).

## Conclusions, limitations and stopping rule

Composition is informative for this constrained within-reference comparison, but class imbalance, representation, decision thresholds, split choice and genomic similarity matter. A 300-base high-purity-window task is not boundary detection or full gene annotation. GFF annotations can be incomplete; fixed windows and three overlapping bases lose context, orientation and reading frame. Within-reference dependence and cross-species domain shift remain. No independent prospective validation, homology-aware split, formal significance claim, biological mutation assay or security certification is made.

This is the frozen v1.0 research checkpoint. Preserve measured artifacts, tests and original notebook. New models, genomes, tuning, homology-aware evaluation and adversarial methods are separate future research, not requirements for this checkpoint. The security module concerns defensive local inputs, source and dependencies; see [threat model](../security/docs/threat_model.md).

## Background

- NCBI GFF3 annotation format: https://www.ncbi.nlm.nih.gov/genbank/genomes_gff/
- Hyatt et al. (2010), Prodigal, BMC Bioinformatics 11:119. https://doi.org/10.1186/1471-2105-11-119
- Whalen et al. (2022), Navigating the pitfalls of applying machine learning in genomics, Nature Reviews Genetics 23:169–181. https://doi.org/10.1038/s41576-021-00434-9
- Roberts et al. (2017), cross-validation for structured data, Ecography 40:913–929. https://doi.org/10.1111/ecog.02881
- Saito & Rehmsmeier (2015), precision–recall and ROC for imbalanced data, PLOS ONE 10:e0118432. https://doi.org/10.1371/journal.pone.0118432
