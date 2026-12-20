"""Reusable scikit-learn model factory for DNA sequence baselines."""
from sklearn.ensemble import RandomForestClassifier
from sklearn.feature_extraction.text import CountVectorizer
from sklearn.pipeline import Pipeline


def make_kmer_random_forest(k: int = 3, n_estimators: int = 100, random_state: int = 42) -> Pipeline:
    """Create a raw-sequence -> k-mer count -> Random Forest pipeline.

    The vectorizer is fitted only on the training partition when the returned
    pipeline is fitted, preventing vocabulary leakage from a held-out split.
    """
    if isinstance(k, bool) or not isinstance(k, int) or k < 1:
        raise ValueError("k must be a positive integer")
    if n_estimators < 1:
        raise ValueError("n_estimators must be positive")
    return Pipeline([
        ("kmer", CountVectorizer(
            tokenizer=lambda sequence: [sequence[i:i+k] for i in range(len(sequence)-k+1)],
            token_pattern=None,
            lowercase=False,
        )),
        ("classifier", RandomForestClassifier(
            n_estimators=n_estimators, random_state=random_state, n_jobs=-1
        )),
    ])
