"""Repeated block holdouts and frozen cross-reference model evaluation."""

import numpy as np
from sklearn.metrics import (
    accuracy_score,
    average_precision_score,
    balanced_accuracy_score,
    classification_report,
    confusion_matrix,
    f1_score,
    roc_auc_score,
)
from sklearn.model_selection import GroupShuffleSplit

from src.evaluation import LABELS, evaluate_models, make_models
from src.features import calculate_gc_content

SPLIT_SEEDS = (42, 43, 44, 45, 46)
METRICS = ("accuracy", "balanced_accuracy", "macro_f1", "intergenic_precision",
           "intergenic_recall", "intergenic_f1", "intergenic_average_precision",
           "intergenic_roc_auc")
COMPLEMENT = str.maketrans("ACGT", "TGCA")


def class_counts(frame):
    return {label: int((frame["label"] == label).sum()) for label in LABELS}


def reverse_complement(sequence):
    return sequence.translate(COMPLEMENT)[::-1]


def canonical_sequence(sequence):
    return min(sequence, reverse_complement(sequence))


def select_grouped_holdout(frame, seed):
    """Use the first deterministic 80/20 group split containing both labels."""
    splitter = GroupShuffleSplit(n_splits=100, test_size=0.20, random_state=seed)
    for train_idx, test_idx in splitter.split(frame, frame["label"], frame["group"]):
        if set(frame.iloc[train_idx]["label"]) == set(LABELS) and set(
            frame.iloc[test_idx]["label"]
        ) == set(LABELS):
            return train_idx, test_idx
    raise ValueError("No valid grouped split containing both labels")


def exact_window_overlap(train, test):
    """Count test windows matching a training window or its reverse complement."""
    seen = {canonical_sequence(seq) for seq in train["sequence"]}
    matched = test["sequence"].map(lambda seq: canonical_sequence(seq) in seen)
    return class_counts(test.loc[matched])


def repeated_grouped_validation(frame, seeds=SPLIT_SEEDS):
    """Repeat fixed grouped splits; report dispersion, not independent-sample CIs."""
    if not seeds or len(set(seeds)) != len(seeds):
        raise ValueError("Provide distinct split seeds")
    runs = []
    seen = set()
    for seed in seeds:
        train_idx, test_idx = select_grouped_holdout(frame, seed)
        train, test = frame.iloc[train_idx], frame.iloc[test_idx]
        test_groups = tuple(sorted(int(group) for group in test["group"].unique()))
        if test_groups in seen:
            raise ValueError("Repeated test group set; revise predeclared seeds")
        seen.add(test_groups)
        run = {
            "seed": seed,
            "train_groups": sorted(int(group) for group in train["group"].unique()),
            "test_groups": list(test_groups),
            "train_class_counts": class_counts(train),
            "test_class_counts": class_counts(test),
            "exact_training_window_match_counts": exact_window_overlap(train, test),
            "models": evaluate_models(frame, train_idx, test_idx),
        }
        runs.append(run)
        print(f"Completed grouped split {seed}", flush=True)
    summary = {}
    for name in runs[0]["models"]:
        summary[name] = {}
        for metric in METRICS:
            values = [run["models"][name][metric] for run in runs]
            summary[name][metric] = {
                "mean": float(np.mean(values)), "sd": float(np.std(values)),
                "min": float(np.min(values)), "max": float(np.max(values)),
            }
    return {"runs": runs, "summary": summary}


def exact_source_match_mask(sequences, source_genome, circular=True):
    """Check every offset on either strand of the source reference, not just its window grid."""
    sequences = list(sequences)
    if not sequences or any(not seq for seq in sequences):
        raise ValueError("Nonempty sequences are required")
    size = max(map(len, sequences))
    if not source_genome or size > len(source_genome):
        raise ValueError("Source must be at least as long as every query")
    searchable = source_genome + source_genome[:size - 1] if circular else source_genome
    return np.array([seq in searchable or reverse_complement(seq) in searchable
                     for seq in sequences], dtype=bool)


def score_predictions(labels, predictions, scores):
    """Score without fitting; preserve undefined metrics for one-class subsets."""
    labels, predictions, scores = map(np.asarray, (labels, predictions, scores))
    if len(labels) == 0:
        return None
    both = set(labels) == set(LABELS)
    positive = labels == "intergenic"
    report = classification_report(labels, predictions, labels=LABELS,
                                   output_dict=True, zero_division=0)
    return {
        "accuracy": float(accuracy_score(labels, predictions)),
        "balanced_accuracy": float(balanced_accuracy_score(labels, predictions)) if both else None,
        "macro_f1": float(f1_score(labels, predictions, labels=LABELS,
                                   average="macro", zero_division=0)) if both else None,
        "intergenic_precision": report["intergenic"]["precision"] if positive.any() else None,
        "intergenic_recall": report["intergenic"]["recall"] if positive.any() else None,
        "intergenic_f1": report["intergenic"]["f1-score"] if positive.any() else None,
        "intergenic_average_precision": float(average_precision_score(positive, scores))
        if both else None,
        "intergenic_roc_auc": float(roc_auc_score(positive, scores)) if both else None,
        "confusion_matrix": confusion_matrix(labels, predictions, labels=LABELS).tolist(),
    }


def describe_frame(frame):
    counts = class_counts(frame)
    gc = frame["sequence"].map(calculate_gc_content)
    return {"n_windows": len(frame), "class_counts": counts,
            "intergenic_prevalence": counts["intergenic"] / len(frame) if len(frame) else None,
            "mean_gc_by_class": {label: float(gc[frame["label"] == label].mean())
                                 if counts[label] else None for label in LABELS}}


def external_validation(source, source_genome, targets):
    """Train on the source reference only, then score frozen models on target references."""
    if set(source["label"]) != set(LABELS):
        raise ValueError("Both training labels are required")
    models = make_models()
    for model in models.values():
        model.fit(source["sequence"], source["label"])
    results = {}
    for name, target in targets.items():
        if set(target["label"]) != set(LABELS):
            raise ValueError("Both target labels are required")
        matches = exact_source_match_mask(target["sequence"], source_genome)
        novel = ~matches
        report = {
            "all_windows": describe_frame(target),
            "exact_source_match_counts": class_counts(target.loc[matches]),
            "no_exact_source_match": describe_frame(target.loc[novel]),
            "models": {},
        }
        for model_name, model in models.items():
            probabilities = model.predict_proba(target["sequence"])
            classes = np.asarray(model.classes_)
            predictions = classes[probabilities.argmax(axis=1)]
            scores = probabilities[:, list(classes).index("intergenic")]
            labels = target["label"].to_numpy()
            report["models"][model_name] = {
                "all_windows": score_predictions(labels, predictions, scores),
                "no_exact_source_match": score_predictions(labels[novel], predictions[novel],
                                                           scores[novel]),
            }
        results[name] = report
        print(f"Completed external reference {name}", flush=True)
    return {"training": describe_frame(source), "targets": results}
