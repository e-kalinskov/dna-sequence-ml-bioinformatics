"""Defensive validation helpers for local bioinformatics inputs."""
from pathlib import Path

DNA_ALPHABET = set("ACGTURYSWKMBDHVN")


def safe_child_path(root: str | Path, user_path: str) -> Path:
    """Resolve user_path beneath root, rejecting traversal and absolute paths."""
    base = Path(root).resolve()
    candidate = (base / user_path).resolve()
    if candidate != base and base not in candidate.parents:
        raise ValueError("path escapes the permitted data directory")
    return candidate


def validate_fasta(text: str, max_bases: int = 50_000_000) -> dict:
    """Validate a simple FASTA document and return record/base counts."""
    if not isinstance(text, str) or len(text) > max_bases + 1_000_000:
        raise ValueError("invalid or oversized FASTA input")
    records, bases, seen_header = 0, 0, False
    for raw in text.splitlines():
        line = raw.strip().upper()
        if not line:
            continue
        if line.startswith(">"):
            if len(line) == 1:
                raise ValueError("empty FASTA header")
            records += 1
            seen_header = True
            continue
        if not seen_header:
            raise ValueError("sequence data before FASTA header")
        invalid = set(line) - DNA_ALPHABET
        if invalid:
            raise ValueError("unsupported FASTA symbols")
        bases += len(line)
        if bases > max_bases:
            raise ValueError("FASTA exceeds maximum base count")
    if records == 0:
        raise ValueError("no FASTA records found")
    return {"records": records, "bases": bases}


def validate_gff3_line(line: str) -> bool:
    """Check basic GFF3 row shape and 1-based inclusive coordinates."""
    if line.startswith("#") or not line.strip():
        return True
    columns = line.rstrip("\n").split("\t")
    if len(columns) != 9:
        raise ValueError("GFF3 row must contain exactly 9 tab-separated columns")
    try:
        start, end = int(columns[3]), int(columns[4])
    except ValueError as exc:
        raise ValueError("GFF3 coordinates must be integers") from exc
    if start < 1 or end < start:
        raise ValueError("invalid GFF3 coordinates")
    if columns[6] not in {"+", "-", ".", "?"}:
        raise ValueError("invalid GFF3 strand")
    return True
