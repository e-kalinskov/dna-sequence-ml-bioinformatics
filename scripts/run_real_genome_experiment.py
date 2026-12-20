"""Download NCBI RefSeq E. coli K-12 MG1655 and compare models on a grouped holdout.

This script downloads a public reference assembly, records SHA-256 provenance,
creates high-purity CDS/intergenic windows, and evaluates four fixed baselines
with genomic-block groups kept separate between train and test.
"""
from __future__ import annotations

import gzip
import hashlib
import json
import platform
import subprocess
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import sklearn
from sklearn.model_selection import GroupShuffleSplit

from src.evaluation import LABELS, SEED, evaluate_models
from src.real_genome import build_labeled_windows

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data" / "real_genome"
OUT = ROOT / "results" / "real_genome"
BASE = "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/005/845/GCF_000005845.2_ASM584v2"
FILES = {
    "fasta": f"{BASE}/GCF_000005845.2_ASM584v2_genomic.fna.gz",
    "gff": f"{BASE}/GCF_000005845.2_ASM584v2_genomic.gff.gz",
}
ASSEMBLY = "GCF_000005845.2"
CHROMOSOME = "NC_000913.3"
WINDOW = 300
BLOCK = 100_000
PURITY = 0.90
# Hashes of the compressed inputs from the archived first Colab run.
REFERENCE_HASHES = {
    "fasta": "a96d3cfa58c88d477013c768f90a11d2386d42a70d566abfb6d9013dcbd24255",
    "gff": "afdf03dc1d06e423d874ee29d9e0df14f5d32baf893f4da9f93aa721eb5f495e",
}


def download(url: str, destination: Path) -> None:
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.exists() and destination.stat().st_size:
        return
    request = urllib.request.Request(url, headers={"User-Agent": "dna-sequence-ml-bioinformatics/1.0"})
    partial = destination.with_suffix(destination.suffix + ".part")
    try:
        with urllib.request.urlopen(request, timeout=60) as response, partial.open("wb") as target:
            while chunk := response.read(1024 * 1024):
                target.write(chunk)
        partial.replace(destination)
    finally:
        partial.unlink(missing_ok=True)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def source_revision():
    """Record the checkout revision when Git metadata is available."""
    try:
        revision = subprocess.run(
            ["git", "rev-parse", "HEAD"], cwd=ROOT, capture_output=True,
            text=True, check=True,
        ).stdout.strip()
        status = subprocess.run(
            ["git", "status", "--porcelain", "--untracked-files=no"],
            cwd=ROOT, capture_output=True, text=True, check=True,
        ).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return {"commit": None, "tracked_files_modified": None}
    return {"commit": revision, "tracked_files_modified": bool(status)}


def read_chromosome_fasta(path: Path, accession: str) -> str:
    sequence_parts = []
    active = False
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith(">"):
                active = line[1:].split()[0] == accession
            elif active:
                sequence_parts.append(line.strip())
    if not sequence_parts:
        raise ValueError(f"FASTA accession {accession} not found")
    return "".join(sequence_parts).upper()


def read_gff_intervals(path: Path, accession: str):
    cds, genes = [], []
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9 or fields[0] != accession:
                continue
            feature = fields[2]
            if feature not in {"CDS", "gene", "pseudogene"}:
                continue
            try:
                start, end = int(fields[3]), int(fields[4])
            except ValueError:
                continue
            if start < 1 or end < start:
                continue
            interval = (start - 1, end)  # GFF3 1-based inclusive -> 0-based half-open
            if feature == "CDS":
                cds.append(interval)
            else:
                genes.append(interval)
    if not cds or not genes:
        raise ValueError("GFF3 did not contain CDS and gene/pseudogene annotations for the selected replicon")
    return cds, genes


def select_group_split(y, groups):
    splitter = GroupShuffleSplit(n_splits=100, test_size=0.20, random_state=SEED)
    for train_idx, test_idx in splitter.split(range(len(y)), y, groups):
        if len(set(y.iloc[train_idx])) == 2 and len(set(y.iloc[test_idx])) == 2:
            return train_idx, test_idx
    raise RuntimeError("Could not find a genomic-block split containing both classes; revise block/window protocol")


def main():
    DATA.mkdir(parents=True, exist_ok=True)
    OUT.mkdir(parents=True, exist_ok=True)
    local = {key: DATA / url.rsplit("/", 1)[1] for key, url in FILES.items()}
    provenance = {}
    for key, url in FILES.items():
        print(f"Preparing {key}: {url}")
        download(url, local[key])
        digest = sha256(local[key])
        if digest != REFERENCE_HASHES[key]:
            raise RuntimeError(f"Reference checksum mismatch for {key}; inspect the input.")
        provenance[key] = {"url": url, "sha256": digest}

    genome = read_chromosome_fasta(local["fasta"], CHROMOSOME)
    cds, genes = read_gff_intervals(local["gff"], CHROMOSOME)
    rows = build_labeled_windows(
        genome, cds, genes, window_size=WINDOW, purity=PURITY, block_size=BLOCK
    )
    frame = pd.DataFrame(rows)
    if frame.empty or frame["label"].nunique() != 2:
        raise RuntimeError("Window construction did not yield both classes")
    train_idx, test_idx = select_group_split(frame["label"], frame["group"])
    train = frame.iloc[train_idx]
    test = frame.iloc[test_idx]
    metrics = {
        "protocol_version": 2,
        "assembly": ASSEMBLY,
        "replicon": CHROMOSOME,
        "evaluated_utc": datetime.now(timezone.utc).isoformat(),
        "window_size": WINDOW,
        "genomic_block_size": BLOCK,
        "purity_threshold": PURITY,
        "n_windows": len(frame),
        "class_counts": frame["label"].value_counts().to_dict(),
        "train_windows": len(train_idx),
        "test_windows": len(test_idx),
        "train_class_counts": train["label"].value_counts().to_dict(),
        "test_class_counts": test["label"].value_counts().to_dict(),
        "train_groups": sorted(int(group) for group in train["group"].unique()),
        "test_groups": sorted(int(group) for group in test["group"].unique()),
        "split_random_state": SEED,
        "confusion_matrix_labels": LABELS,
        "provenance": provenance,
        "source_revision": source_revision(),
        "environment": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "pandas": pd.__version__,
            "scikit_learn": sklearn.__version__,
        },
        "models": evaluate_models(frame, train_idx, test_idx),
        "notes": [
            "Protocol v2 includes windows exactly at the 90% intergenic purity cutoff.",
            "All four models use the same fixed genomic-block holdout.",
            "Intergenic is the positive class for average precision and ROC-AUC.",
            "Default prediction thresholds; no test-set threshold tuning or model selection.",
            "One reference chromosome; no independent-strain validation.",
            "Data checksums match the archived run, not an independently authenticated manifest.",
        ],
    }
    output = OUT / "ecoli_k12_model_comparison.json"
    output.write_text(json.dumps(metrics, indent=2) + "\n", encoding="utf-8")
    print(f"Saved metrics and data provenance to {output.relative_to(ROOT)}")
    for name, values in metrics["models"].items():
        print(
            f"{name}: accuracy={values['accuracy']:.3f}; "
            f"balanced accuracy={values['balanced_accuracy']:.3f}; "
            f"intergenic AP={values['intergenic_average_precision']:.3f}"
        )


if __name__ == "__main__":
    main()
