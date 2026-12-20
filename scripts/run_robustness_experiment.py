"""Reproduce random-noise robustness on the protocol-v2 genomic block split."""

import json
import platform
from datetime import datetime, timezone

import numpy as np
import pandas as pd
import sklearn

from scripts import run_real_genome_experiment as reference
from src.evaluation import LABELS, SEED
from src.real_genome import build_labeled_windows
from src.robustness import (
    AUGMENTATION_COUNT,
    DEFAULT_COUNTS,
    DEFAULT_REPEATS,
    ROBUSTNESS_SEED,
    evaluate_robustness,
)


def main():
    inputs, provenance = {}, {}
    for key, url in reference.FILES.items():
        path = reference.DATA / url.rsplit("/", 1)[1]
        reference.download(url, path)
        digest = reference.sha256(path)
        if digest != reference.REFERENCE_HASHES[key]:
            raise RuntimeError(f"Reference checksum mismatch for {key}; inspect input.")
        inputs[key] = path
        provenance[key] = {"url": url, "sha256": digest}
    genome = reference.read_chromosome_fasta(inputs["fasta"], reference.CHROMOSOME)
    cds, genes = reference.read_gff_intervals(inputs["gff"], reference.CHROMOSOME)
    frame = pd.DataFrame(build_labeled_windows(
        genome, cds, genes, window_size=reference.WINDOW,
        purity=reference.PURITY, block_size=reference.BLOCK,
    ))
    train_idx, test_idx = reference.select_group_split(frame["label"], frame["group"])
    train, test = frame.iloc[train_idx], frame.iloc[test_idx]
    report = {
        "robustness_protocol_version": 1,
        "reference_protocol_version": 2,
        "assembly": reference.ASSEMBLY,
        "replicon": reference.CHROMOSOME,
        "evaluated_utc": datetime.now(timezone.utc).isoformat(),
        "window_size": reference.WINDOW,
        "genomic_block_size": reference.BLOCK,
        "purity_threshold": reference.PURITY,
        "train_class_counts": train["label"].value_counts().to_dict(),
        "test_class_counts": test["label"].value_counts().to_dict(),
        "train_groups": sorted(int(g) for g in train["group"].unique()),
        "test_groups": sorted(int(g) for g in test["group"].unique()),
        "split_random_state": SEED,
        "confusion_matrix_labels": LABELS,
        "provenance": provenance,
        "source_revision": reference.source_revision(),
        "source_file_hashes": {name: reference.sha256(reference.ROOT / name) for name in (
            "src/robustness.py", "src/evaluation.py", "src/real_genome.py", "src/features.py",
            "scripts/run_real_genome_experiment.py", "scripts/run_robustness_experiment.py",
        )},
        "environment": {
            "python": platform.python_version(), "numpy": np.__version__,
            "pandas": pd.__version__, "scikit_learn": sklearn.__version__,
        },
        "substitution_counts": list(DEFAULT_COUNTS),
        "repeats_per_nonzero_level": DEFAULT_REPEATS,
        "seed": ROBUSTNESS_SEED,
        "augmentation": {
            "model": "kmer_logistic_augmented", "noisy_copies_per_train_window": 1,
            "substitutions_per_copy": AUGMENTATION_COUNT, "seed": ROBUSTNESS_SEED,
        },
        "models": evaluate_robustness(frame, train_idx, test_idx),
        "notes": [
            "Non-adaptive, uniformly random distinct-position base substitutions.",
            ("Perturbed windows inherit reference labels for stress testing only; no biological"
             " function or viability is inferred."),
            "Identical perturbed test windows for all models; no fit or tuning on test blocks.",
            "Augmentation uses clean and noisy training windows only, with fixed settings.",
            "SD describes random-noise realizations, not uncertainty across genomic splits.",
            "Exploratory reuse of one reference chromosome and previously inspected split.",
            "No worst-case, targeted adversarial, or independent-strain claim.",
        ],
    }
    reference.OUT.mkdir(parents=True, exist_ok=True)
    output = reference.OUT / "ecoli_k12_noise_robustness.json"
    output.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(f"Saved {output.relative_to(reference.ROOT)}")


if __name__ == "__main__":
    main()
