"""Controlled random input-noise evaluation for the project's own models.

This is a non-adaptive robustness stress test, not a biologically validated
mutation model or an adversarial-attack benchmark.
"""

import numpy as np
import pandas as pd
from sklearn.metrics import (
    accuracy_score,
    average_precision_score,
    balanced_accuracy_score,
    confusion_matrix,
    f1_score,
    precision_score,
    recall_score,
)

from src.evaluation import LABELS, make_models

BASES = "ACGT"
COMPLEMENT = str.maketrans("ACGT", "TGCA")
ROBUSTNESS_SEED = 20261220
DEFAULT_COUNTS = (0, 1, 3, 6, 15, 30)
DEFAULT_REPEATS = 5
AUGMENTATION_COUNT = 3


def substitute(sequence, count, rng):
    """Change exactly count distinct positions to different canonical bases."""
    if not isinstance(sequence, str) or not sequence or set(sequence) - set(BASES):
        raise ValueError("a nonempty uppercase ACGT sequence is required")
    if isinstance(count, bool) or not isinstance(count, (int, np.integer)):
        raise TypeError("count must be an integer")
    if not 0 <= count <= len(sequence):
        raise ValueError("count must be between zero and sequence length")
    if count == 0:
        return sequence
    letters = list(sequence)
    positions = rng.choice(len(letters), size=count, replace=False)
    offsets = rng.integers(1, 4, size=count)
    for pos, offset in zip(positions, offsets):
        letters[pos] = BASES[(BASES.index(letters[pos]) + offset) % 4]
    return "".join(letters)


def perturb(sequences, count, seed):
    """Return reproducible independent, length-preserving perturbations."""
    rng = np.random.default_rng(seed)
    return [substitute(seq, count, rng) for seq in sequences]


def reverse_complement(sequence):
    return sequence.translate(COMPLEMENT)[::-1]


def predictions(model, sequences):
    """Use default maximum-probability class (first class breaks ties)."""
    probabilities = model.predict_proba(sequences)
    classes = np.asarray(model.classes_)
    return classes[probabilities.argmax(axis=1)], probabilities[:, list(classes).index("intergenic")]


def score(y, pred, scores, clean_pred):
    y = np.asarray(y)
    pred = np.asarray(pred)
    clean_pred = np.asarray(clean_pred)
    changed = pred != clean_pred
    clean_correct = clean_pred == y
    intergenic = y == "intergenic"
    return {
        "accuracy": float(accuracy_score(y, pred)),
        "balanced_accuracy": float(balanced_accuracy_score(y, pred)),
        "macro_f1": float(f1_score(y, pred, average="macro", zero_division=0)),
        "intergenic_precision": float(precision_score(y, pred, pos_label="intergenic",
                                                       zero_division=0)),
        "intergenic_recall": float(recall_score(y, pred, pos_label="intergenic")),
        "intergenic_f1": float(f1_score(y, pred, pos_label="intergenic", zero_division=0)),
        "intergenic_average_precision": float(average_precision_score(intergenic, scores)),
        "prediction_flip_rate": float(changed.mean()),
        "cds_flip_rate": float(changed[~intergenic].mean()),
        "intergenic_flip_rate": float(changed[intergenic].mean()),
        "new_error_count": int((clean_correct & (pred != y)).sum()),
        "corrected_error_count": int((~clean_correct & (pred == y)).sum()),
        "confusion_matrix": confusion_matrix(y, pred, labels=LABELS).tolist(),
    }


def summarize(trials):
    """Mean and population SD across noise realizations, not sampling CIs."""
    return {
        key: {"mean": float(np.mean([row[key] for row in trials])),
              "sd": float(np.std([row[key] for row in trials]))}
        for key, value in trials[0].items() if isinstance(value, (float, int))
    }


def evaluate_robustness(frame, train_idx, test_idx, counts=DEFAULT_COUNTS,
                        repeats=DEFAULT_REPEATS, augmentation_count=AUGMENTATION_COUNT):
    """Fit once on clean training blocks; compare a fixed training-only defense."""
    train, test = frame.iloc[train_idx], frame.iloc[test_idx]
    if set(train["group"]) & set(test["group"]):
        raise ValueError("Training and test genomic blocks overlap")
    if set(train["label"]) != set(LABELS) or set(test["label"]) != set(LABELS):
        raise ValueError("Both classes are required in each partition")
    counts = tuple(counts)
    if not counts or counts[0] != 0 or len(set(counts)) != len(counts) or repeats < 1:
        raise ValueError("counts must begin with zero, be unique, and repeats must be positive")
    all_sequences = frame["sequence"]
    lengths = all_sequences.str.len().unique()
    if len(lengths) != 1 or not 1 <= augmentation_count <= lengths[0]:
        raise ValueError("equal window lengths and a valid positive augmentation count are required")
    if any(not isinstance(c, (int, np.integer)) or not 0 <= c <= lengths[0] for c in counts):
        raise ValueError("invalid substitution count")
    models = make_models()
    for model in models.values():
        model.fit(train["sequence"], train["label"])
    # One fixed defence: one noisy copy of every training window, with the same
    # reference annotation. Never augment, fit or tune using held-out labels.
    augmented = make_models()["kmer_logistic"]
    noisy_train = perturb(train["sequence"], augmentation_count, ROBUSTNESS_SEED)
    augmented.fit(pd.concat([train["sequence"], pd.Series(noisy_train)], ignore_index=True),
                  pd.concat([train["label"], train["label"]], ignore_index=True))
    models["kmer_logistic_augmented"] = augmented

    sequences = test["sequence"].tolist()
    y = test["label"].to_numpy()
    clean = {name: predictions(model, sequences) for name, model in models.items()}
    rc = [reverse_complement(seq) for seq in sequences]
    results = {}
    for name, model in models.items():
        clean_pred, clean_scores = clean[name]
        rc_pred, rc_scores = predictions(model, rc)
        results[name] = {
            "clean": score(y, clean_pred, clean_scores, clean_pred),
            "reverse_complement_control": {
                "prediction_flip_rate": float((rc_pred != clean_pred).mean()),
                "max_absolute_score_difference": float(np.max(np.abs(rc_scores - clean_scores))),
            },
            "substitution_levels": [],
        }

    for count in counts:
        trials = {name: [] for name in models}
        seeds = []
        for trial in range(1 if count == 0 else repeats):
            seed = [ROBUSTNESS_SEED, int(count), trial, 1]
            seeds.append(seed)
            fragments = perturb(sequences, count, seed)
            # Exact same realization is supplied to every model.
            for name, model in models.items():
                pred, scores = clean[name] if count == 0 else predictions(model, fragments)
                trials[name].append(score(y, pred, scores, clean[name][0]))
        for name in models:
            results[name]["substitution_levels"].append({
                "substitutions_per_window": int(count),
                "fraction_of_window": float(count / lengths[0]),
                "seeds": seeds,
                "trials": trials[name],
                "summary": summarize(trials[name]),
            })
        print(f"Completed {count} substitutions/window", flush=True)
    return results
