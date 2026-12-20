"""Visualize grouped split sensitivity and transfer without target training."""

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

MODELS = {"majority": "Majority", "gc_logistic": "GC logistic",
          "kmer_logistic": "3-mer logistic", "kmer_random_forest": "3-mer RF"}
COLORS = ("#888888", "#e49c2b", "#2364aa", "#d14e42")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=Path(
        "results/real_genome/cross_reference_validation.json"))
    parser.add_argument("--output", type=Path, default=Path(
        "results/real_genome/cross_reference_validation.png"))
    args = parser.parse_args()
    report = json.loads(args.input.read_text())
    targets = report["external_validation"]["targets"]
    source = report["repeated_grouped_holdouts"]["summary"]
    targets_order = [("ecoli_k12_w3110", "all_windows"),
                     ("ecoli_k12_w3110", "no_exact_source_match"),
                     ("bsubtilis_168", "all_windows"),
                     ("bsubtilis_168", "no_exact_source_match")]
    ticks = ["MG1655\n5 grouped splits"]
    for genome, subset in targets_order:
        name = "W3110" if genome == "ecoli_k12_w3110" else "B. subtilis"
        label = "all" if subset == "all_windows" else "no exact"
        stats = targets[genome][subset]
        count = stats["n_windows"]
        minority = stats["class_counts"]["intergenic"]
        ticks.append(f"{name}\n{label} (n={count:,})\nIG={minority:,}")
    metrics = [("balanced_accuracy", "Balanced accuracy"),
               ("intergenic_average_precision", "Intergenic average precision"),
               ("intergenic_recall", "Intergenic recall"),
               ("intergenic_precision", "Intergenic precision")]
    fig, axes = plt.subplots(2, 2, figsize=(16, 8.5), sharex=True)
    x = np.arange(len(ticks))
    width = 0.19
    for ax, (metric, title) in zip(axes.flat, metrics):
        for i, ((key, label), color) in enumerate(zip(MODELS.items(), COLORS)):
            vals = [source[key][metric]["mean"]]
            for genome, subset in targets_order:
                value = targets[genome]["models"][key][subset]
                vals.append(value[metric] if value and value[metric] is not None else np.nan)
            positions = x + (i - 1.5) * width
            ax.bar(positions, vals, width=width, label=label, color=color, alpha=0.93)
            ax.errorbar(positions[0], vals[0], yerr=source[key][metric]["sd"], fmt="none",
                        color="black", linewidth=1, capsize=3)
        ax.set_title(title)
        ax.set_ylim(0, 1.05)
        ax.set_xticks(x, ticks, fontsize=9)
        ax.grid(axis="y", alpha=0.2)
        ax.set_axisbelow(True)
        ax.axvline(0.5, color="#b0b0b0", linestyle="--", linewidth=0.8)
    fig.suptitle("Within-reference split sensitivity and frozen cross-reference transfer", fontsize=16)
    handles, labels = axes.flat[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", bbox_to_anchor=(0.5, 0.035), ncol=4)
    fig.text(0.5, 0.01, "Error bars: SD across source holdouts only. IG = intergenic windows. External targets: no fitting.",
             ha="center", fontsize=9)
    fig.tight_layout(rect=(0, 0.10, 1, 0.94))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.output, dpi=180, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
