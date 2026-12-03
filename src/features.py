"""Utility functions for basic DNA sequence feature extraction.

The functions in this module operate on DNA strings containing A, C, G, T,
and optionally N (an ambiguous nucleotide). Windows containing N are omitted
from k-mer output; GC content is calculated over canonical A/C/G/T bases.
"""

from collections.abc import Iterable


_VALID_DNA_SYMBOLS = frozenset("ACGTN")
_CANONICAL_BASES = frozenset("ACGT")


def _normalize_sequence(sequence: str) -> str:
    """Return an uppercase DNA sequence after validating its alphabet."""
    if not isinstance(sequence, str):
        raise TypeError("sequence must be a string")

    normalized = "".join(sequence.split()).upper()
    invalid = set(normalized) - _VALID_DNA_SYMBOLS
    if invalid:
        symbols = ", ".join(sorted(invalid))
        raise ValueError(f"Unsupported DNA symbol(s): {symbols}")
    return normalized


def calculate_gc_content(sequence: str) -> float:
    """Calculate GC fraction among unambiguous A/C/G/T nucleotides.

    Ambiguous ``N`` symbols are excluded from the denominator. A sequence
    containing no canonical nucleotides raises ValueError.
    """
    normalized = _normalize_sequence(sequence)
    canonical_count = sum(base in _CANONICAL_BASES for base in normalized)
    if canonical_count == 0:
        raise ValueError("sequence must contain at least one A, C, G, or T")

    gc_count = normalized.count("G") + normalized.count("C")
    return gc_count / canonical_count


def generate_kmers(sequence: str, k: int = 3) -> list[str]:
    """Return overlapping canonical DNA k-mers of length ``k``.

    Any window containing an ambiguous ``N`` is skipped.
    """
    normalized = _normalize_sequence(sequence)
    if isinstance(k, bool) or not isinstance(k, int):
        raise TypeError("k must be an integer")
    if k < 1:
        raise ValueError("k must be at least 1")

    return [
        normalized[index:index + k]
        for index in range(len(normalized) - k + 1)
        if set(normalized[index:index + k]).issubset(_CANONICAL_BASES)
    ]


def kmer_tokenizer(sequence: str, k: int = 3) -> list[str]:
    """Tokenizer suitable for scikit-learn's CountVectorizer."""
    return generate_kmers(sequence, k=k)
