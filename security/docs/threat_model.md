# Threat model (initial scope)

## Assets
- Source code and dependencies.
- Public genomic inputs and their provenance/integrity metadata.
- Training/evaluation datasets, labels, and model artifacts.
- CI credentials and repository write permissions.

## Trust boundaries
- Downloaded FASTA/GFF3 files are untrusted inputs until validated.
- Model artifacts are trusted only when provenance and checksums are verified.
- CI workflows run with least privilege and should not expose secrets to untrusted pull requests.

## Threats and mitigations
- Path traversal: resolve file paths beneath an explicit data root.
- Malformed/oversized sequence files: enforce format, alphabet, and size limits.
- Accidental secret commits: use secret scanning and repository secret protection.
- Vulnerable dependencies: run dependency audits and update reviewed versions.
- Data tampering: record source accession, retrieval date, and SHA-256.
- Sequence perturbations: evaluate random, non-adaptive substitutions on held-out windows and compare training-only noise augmentation. Track class-specific errors because a low overall flip rate can conceal minority-class degradation. This is a defensive stress test, not a worst-case adversarial-security guarantee; mutations are not assumed biologically label-preserving.

## Limitations
These checks are a starter baseline. They are not a penetration test, do not guarantee absence of vulnerabilities, and need to be adapted as the project grows.
