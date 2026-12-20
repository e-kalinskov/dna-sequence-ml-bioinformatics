"""Reference-genome utilities for the E. coli CDS/intergenic experiment.

Coordinates are represented internally as zero-based, half-open intervals.
"""
from __future__ import annotations

from collections.abc import Iterable


def merge_intervals(intervals: Iterable[tuple[int, int]]) -> list[tuple[int, int]]:
    """Merge overlapping or adjacent zero-based half-open intervals."""
    ordered = sorted((int(start), int(end)) for start, end in intervals if end > start)
    merged: list[list[int]] = []
    for start, end in ordered:
        if start < 0:
            raise ValueError("interval coordinates must be non-negative")
        if not merged or start > merged[-1][1]:
            merged.append([start, end])
        else:
            merged[-1][1] = max(merged[-1][1], end)
    return [(start, end) for start, end in merged]


def overlap_length(start: int, end: int, intervals: list[tuple[int, int]]) -> int:
    """Return the number of bases in [start, end) covered by merged intervals."""
    if start < 0 or end < start:
        raise ValueError("invalid query interval")
    total = 0
    for left, right in intervals:
        if right <= start:
            continue
        if left >= end:
            break
        total += max(0, min(end, right) - max(start, left))
    return total


def build_labeled_windows(
    sequence: str,
    cds_intervals: list[tuple[int, int]],
    gene_intervals: list[tuple[int, int]],
    window_size: int = 300,
    purity: float = 0.90,
    block_size: int = 100_000,
) -> list[dict]:
    """Build non-overlapping high-purity CDS/intergenic windows.

    CDS windows need >= purity CDS coverage. Intergenic windows need <=
    (1-purity) coverage by the union of annotated gene/pseudogene intervals.
    Ambiguous/mixed windows are discarded. Groups are genomic blocks, ensuring
    windows from the same block remain in one evaluation partition.
    """
    if window_size < 1 or block_size < 1 or not 0.5 < purity <= 1:
        raise ValueError("invalid windowing parameters")
    seq = sequence.upper()
    if set(seq) - set("ACGTN"):
        raise ValueError("sequence contains unsupported symbols")
    cds = merge_intervals(cds_intervals)
    genes = merge_intervals(gene_intervals)
    windows = []
    # Reset the non-overlapping window grid at each block boundary so no
    # sequence window can straddle two groups and leak across the split.
    for block_start in range(0, len(seq), block_size):
        block_end = min(block_start + block_size, len(seq))
        for start in range(block_start, block_end - window_size + 1, window_size):
            end = start + window_size
            fragment = seq[start:end]
            if "N" in fragment:
                continue
            cds_fraction = overlap_length(start, end, cds) / window_size
            outside_gene_fraction = (window_size - overlap_length(start, end, genes)) / window_size
            if cds_fraction >= purity:
                label = "CDS"
            elif outside_gene_fraction >= purity:
                label = "intergenic"
            else:
                continue
            windows.append({
                "sequence": fragment,
                "label": label,
                "start": start,
                "end": end,
                "group": block_start // block_size,
            })
    return windows


def canonical_kmer_tokens(sequence: str, k: int = 3) -> list[str]:
    """Return strand-invariant k-mer tokens using reverse-complement canonicalization.

    Each k-mer and its reverse complement map to the lexicographically smaller
    representation. This prevents a purely arbitrary reference-strand choice
    from creating distinct features for the same double-stranded DNA motif.
    """
    if isinstance(k, bool) or not isinstance(k, int) or k < 1:
        raise ValueError("k must be a positive integer")
    seq = sequence.upper()
    if set(seq) - set("ACGT"):
        raise ValueError("sequence must contain only unambiguous A/C/G/T bases")
    complement = str.maketrans("ACGT", "TGCA")
    tokens = []
    for index in range(len(seq) - k + 1):
        word = seq[index:index + k]
        reverse = word.translate(complement)[::-1]
        tokens.append(min(word, reverse))
    return tokens
