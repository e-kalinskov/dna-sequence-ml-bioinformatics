# Security module

Defensive security checks for this repository's own source code, data inputs, and ML workflow. Use only on systems and files you own or are authorized to assess.

## Checks
- FASTA/GFF3 basic structural and alphabet validation.
- Safe path resolution to prevent path traversal when handling user-supplied filenames.
- Heuristic secret-like string detection (does not print matched values).
- Bandit, Ruff, and pip-audit integration where installed.

## Run
```bash
pip install -r security/requirements-security.txt
python -m pytest security/tests -q
python security/scripts/run_audit.py
```

Reports are written to `security/reports/security_audit.json`. Review reports before publishing; scanners can produce false positives and cannot prove security.

## Input integrity
The experiment runner checks the SHA-256 digests of the reference FASTA and GFF3 against the archived run before parsing them. This detects changes relative to that snapshot; it is not a signed upstream manifest.

## Future work
Model artifact provenance and further controlled robustness checks remain planned. No testing of third-party systems is in scope.
