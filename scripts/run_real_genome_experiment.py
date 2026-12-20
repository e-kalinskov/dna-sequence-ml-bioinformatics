"""Download NCBI RefSeq E. coli K-12 MG1655 and run a grouped baseline.

This script downloads a public reference assembly, records SHA-256 provenance,
creates high-purity CDS/intergenic windows, and evaluates a k-mer Random Forest
with genomic-block groups kept separate between train and test.
"""
from __future__ import annotations

import gzip
import hashlib
import json
import urllib.request
from datetime import UTC, datetime
from pathlib import Path

import pandas as pd
from sklearn.ensemble import RandomForestClassifier
from sklearn.feature_extraction.text import CountVectorizer
from sklearn.metrics import (
    accuracy_score,
    classification_report,
    confusion_matrix,
    roc_auc_score,
)
from sklearn.model_selection import GroupShuffleSplit
from sklearn.pipeline import Pipeline

from src.real_genome import build_labeled_windows, canonical_kmer_tokens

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


def download(url: str, destination: Path) -> None:
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.exists() and destination.stat().st_size:
        return
    request = urllib.request.Request(url, headers={"User-Agent": "dna-sequence-ml-bioinformatics/1.0"})
    with urllib.request.urlopen(request, timeout=60) as response, destination.open("wb") as target:
        while chunk := response.read(1024 * 1024):
            target.write(chunk)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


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
    splitter = GroupShuffleSplit(n_splits=100, test_size=0.20, random_state=42)
    for train_idx, test_idx in splitter.split(range(len(y)), y, groups):
        if len(set(y.iloc[train_idx])) == 2 and len(set(y.iloc[test_idx])) == 2:
            return train_idx, test_idx
    raise RuntimeError("Could not find a genomic-block split containing both classes; revise block/window protocol")


def main():
    DATA.mkdir(parents=True, exist_ok=True)
    OUT.mkdir(parents=True, exist_ok=True)
    local = {key: DATA / url.rsplit("/", 1)[1] for key, url in FILES.items()}
    for key, url in FILES.items():
        print(f"Downloading {key}: {url}")
        download(url, local[key])

    genome = read_chromosome_fasta(local["fasta"], CHROMOSOME)
    cds, genes = read_gff_intervals(local["gff"], CHROMOSOME)
    windows = build_labeled_windows(genome, cds, genes, window_size=WINDOW, block_size=BLOCK)
    frame = pd.DataFrame(windows)
    if frame.empty or frame["label"].nunique() != 2:
        raise RuntimeError("Window construction did not yield both CDS and intergenic classes")
    counts = frame["label"].value_counts().to_dict()
    print(f"Genome length: {len(genome):,}; windows: {len(frame):,}; classes: {counts}")

    train_idx, test_idx = select_group_split(frame["label"], frame["group"])
    model = Pipeline([
        ("kmer", CountVectorizer(tokenizer=canonical_kmer_tokens, token_pattern=None, lowercase=False)),
        ("classifier", RandomForestClassifier(
            n_estimators=300, class_weight="balanced", random_state=42, n_jobs=-1
        )),
    ])
    model.fit(frame["sequence"].iloc[train_idx], frame["label"].iloc[train_idx])
    pred = model.predict(frame["sequence"].iloc[test_idx])
    probabilities = model.predict_proba(frame["sequence"].iloc[test_idx])
    classes = list(model.named_steps["classifier"].classes_)
    positive_index = classes.index("CDS")
    y_test = frame["label"].iloc[test_idx]
    metrics = {
        "assembly": ASSEMBLY,
        "replicon": CHROMOSOME,
        "retrieved_utc": datetime.now(UTC).isoformat(),
        "window_size": WINDOW,
        "genomic_block_size": BLOCK,
        "purity_threshold": 0.90,
        "n_windows": len(frame),
        "class_counts": {str(k): int(v) for k, v in counts.items()},
        "train_windows": len(train_idx),
        "test_windows": len(test_idx),
        "train_groups": int(frame["group"].iloc[train_idx].nunique()),
        "test_groups": int(frame["group"].iloc[test_idx].nunique()),
        "accuracy": float(accuracy_score(y_test, pred)),
        "classification_report": classification_report(y_test, pred, output_dict=True, zero_division=0),
        "confusion_matrix_labels": classes,
        "confusion_matrix": confusion_matrix(y_test, pred, labels=classes).tolist(),
        "roc_auc_cds": float(roc_auc_score((y_test == "CDS").astype(int), probabilities[:, positive_index])),
        "provenance": {key: {"url": FILES[key], "sha256": sha256(path)} for key, path in local.items()},
        "notes": [
            "Single reference chromosome; this is not external-strain validation.",
            "Only high-purity fixed windows are retained; mixed/ambiguous windows are discarded.",
            "Genomic blocks are kept separate between train and test to reduce local sequence leakage.",
            "CDS is defined by annotated CDS coverage; intergenic is outside the union of gene/pseudogene intervals.",
            "Performance is descriptive and requires independent validation on another strain/assembly."
        ],
    }
    output = OUT / "ecoli_k12_grouped_baseline.json"
    output.write_text(json.dumps(metrics, indent=2), encoding="utf-8")
    print(f"Saved metrics and data provenance to {output.relative_to(ROOT)}")
    print(f"Accuracy: {metrics['accuracy']:.3f}; ROC-AUC (CDS): {metrics['roc_auc_cds']:.3f}")


if __name__ == "__main__":
    main()
