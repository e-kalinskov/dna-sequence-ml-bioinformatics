# Model artifacts

The current Random Forest is trained in the original notebook and is not yet committed as a serialized binary artifact. This is intentional: model binaries should only be added with documented training code, dependency versions, dataset provenance/checksum, random seeds, evaluation report, and a clear license/provenance record.

Future artifacts should include a SHA-256 checksum and must be loaded only from trusted sources. Never use unsafe pickle/joblib files from untrusted sources.
