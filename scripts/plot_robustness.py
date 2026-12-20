"""Plot measured mean and SD across controlled noise realizations."""

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

NAMES = {
    "majority": "Majority", "gc_logistic": "GC logistic",
    "kmer_logistic": "3-mer logistic", "kmer_random_forest": "3-mer RF",
    "kmer_logistic_augmented": "3-mer logistic + augmentation",
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=Path(
        "results/real_genome/ecoli_k12_noise_robustness.json"))
    parser.add_argument("--output", type=Path, default=Path("results/real_genome/noise_robustness.png"))
    args = parser.parse_args()
    report = json.loads(args.input.read_text())
    fig, axes = plt.subplots(2, 3, figsize=(15, 8), sharex=True)
    metrics = [
        ("balanced_accuracy", "Balanced accuracy"),
        ("intergenic_recall", "Intergenic recall"),
        ("intergenic_precision", "Intergenic precision"),
        ("intergenic_average_precision", "Intergenic average precision"),
        ("prediction_flip_rate", "Overall prediction flip rate"),
        ("intergenic_flip_rate", "Intergenic prediction flip rate"),
    ]
    colors = ["#777777", "#e49c2b", "#2364aa", "#d14e42", "#13866f"]
    for (model, label), color in zip(NAMES.items(), colors):
        levels = report["models"][model]["substitution_levels"]
        x = [100 * level["fraction_of_window"] for level in levels]
        for ax, (metric, title) in zip(axes.flat, metrics):
            means = [level["summary"][metric]["mean"] for level in levels]
            sd = [level["summary"][metric]["sd"] for level in levels]
            ax.errorbar(x, means, yerr=sd, color=color, marker="o", markersize=4,
                        linewidth=1.6, capsize=2, label=label)
            ax.set_title(title)
            ax.set_xlabel("Bases substituted (%)")
            ax.set_ylim(-0.02, 1.02)
            ax.grid(alpha=0.2)
    handles, labels = axes.flat[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", bbox_to_anchor=(0.5, 0.015), ncol=3)
    fig.suptitle("E. coli K-12 reference-window robustness | mean ± SD across noise draws")
    fig.tight_layout(rect=(0, 0.11, 1, 0.94))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.output, dpi=180, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
