"""Plot the measured scores from the archived reference comparison."""

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
PUBLISHED = ROOT / "results" / "published"


def main():
    report = json.loads((PUBLISHED / "ecoli_k12_model_comparison.json").read_text())
    names = {
        "majority": "Majority class",
        "gc_logistic": "GC logistic",
        "kmer_logistic": "3-mer logistic",
        "kmer_random_forest": "3-mer RF",
    }
    models = report["models"]
    x = np.arange(len(names))
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8), layout="constrained")
    panels = [
        ("Overall evaluation", ["accuracy", "balanced_accuracy"],
         ["Accuracy", "Balanced accuracy"], ["#49749a", "#ce8935"]),
        ("Intergenic evaluation", ["intergenic_precision", "intergenic_recall",
                                    "intergenic_average_precision"],
         ["Precision", "Recall", "Average precision"],
         ["#49749a", "#ce8935", "#357d70"]),
    ]
    for ax, (title, keys, labels, colors) in zip(axes, panels):
        width = 0.75 / len(keys)
        for i, (key, label, color) in enumerate(zip(keys, labels, colors)):
            positions = x + (i - (len(keys) - 1) / 2) * width
            values = [models[name][key] for name in names]
            ax.bar(positions, values, width=width, label=label, color=color)
        ax.set_title(title, fontsize=12)
        ax.set_xticks(x, names.values(), rotation=18, ha="right")
        ax.set_ylim(0, 1.08)
        ax.set_ylabel("Score")
        ax.grid(axis="y", alpha=0.2)
        ax.set_axisbelow(True)
        ax.spines[["top", "right"]].set_visible(False)
        ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.22),
                  ncol=len(keys), frameon=False, fontsize=9)
    fig.suptitle("E. coli K-12: genomic-block holdout (protocol v2)", fontsize=14)
    fig.savefig(PUBLISHED / "model_comparison.png", dpi=160, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
