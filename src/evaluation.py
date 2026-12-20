"""Fixed model comparison for the CDS/intergenic reference-genome study."""

import numpy as np
from sklearn.dummy import DummyClassifier
from sklearn.ensemble import RandomForestClassifier
from sklearn.feature_extraction.text import CountVectorizer
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (
    accuracy_score,
    average_precision_score,
    balanced_accuracy_score,
    classification_report,
    confusion_matrix,
    f1_score,
    roc_auc_score,
)
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import FunctionTransformer, StandardScaler

from src.features import calculate_gc_content
from src.real_genome import canonical_kmer_tokens

LABELS = ["CDS", "intergenic"]
SEED = 42


def gc_features(sequences):
    """Return one GC fraction per sequence, as a two-dimensional array."""
    return np.array([[calculate_gc_content(sequence)] for sequence in sequences])


def kmer_vectorizer():
    return CountVectorizer(
        tokenizer=canonical_kmer_tokens, token_pattern=None, lowercase=False
    )


def make_models():
    """Define all comparisons before looking at test-set predictions."""
    return {
        "majority": Pipeline([
            ("gc", FunctionTransformer(gc_features)),
            ("classifier", DummyClassifier(strategy="most_frequent")),
        ]),
        "gc_logistic": Pipeline([
            ("gc", FunctionTransformer(gc_features)),
            ("scale", StandardScaler()),
            ("classifier", LogisticRegression(class_weight="balanced", max_iter=2000)),
        ]),
        "kmer_logistic": Pipeline([
            ("kmer", kmer_vectorizer()),
            ("scale", StandardScaler(with_mean=False)),
            ("classifier", LogisticRegression(class_weight="balanced", max_iter=2000)),
        ]),
        "kmer_random_forest": Pipeline([
            ("kmer", kmer_vectorizer()),
            ("classifier", RandomForestClassifier(
                n_estimators=300, class_weight="balanced", random_state=SEED, n_jobs=-1
            )),
        ]),
    }


def evaluate_models(frame, train_idx, test_idx):
    """Fit on training windows only and score every model on the same holdout."""
    train = frame.iloc[train_idx]
    test = frame.iloc[test_idx]
    if set(train["group"]) & set(test["group"]):
        raise ValueError("Training and test genomic blocks overlap")
    if set(train["label"]) != set(LABELS) or set(test["label"]) != set(LABELS):
        raise ValueError("Both classes are required in each partition")

    y_train = train["label"]
    y_test = test["label"]
    minority = (y_test == "intergenic").astype(int)
    results = {}
    for name, model in make_models().items():
        model.fit(train["sequence"], y_train)
        pred = model.predict(test["sequence"])
        probabilities = model.predict_proba(test["sequence"])
        positive_index = list(model.classes_).index("intergenic")
        scores = probabilities[:, positive_index]
        report = classification_report(y_test, pred, labels=LABELS, output_dict=True,
                                       zero_division=0)
        results[name] = {
            "accuracy": float(accuracy_score(y_test, pred)),
            "balanced_accuracy": float(balanced_accuracy_score(y_test, pred)),
            "macro_f1": float(f1_score(y_test, pred, average="macro", zero_division=0)),
            "intergenic_precision": report["intergenic"]["precision"],
            "intergenic_recall": report["intergenic"]["recall"],
            "intergenic_f1": report["intergenic"]["f1-score"],
            "intergenic_average_precision": float(average_precision_score(minority, scores)),
            "intergenic_roc_auc": float(roc_auc_score(minority, scores)),
            "confusion_matrix": confusion_matrix(y_test, pred, labels=LABELS).tolist(),
            "classification_report": report,
        }
    return results
