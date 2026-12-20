import pytest

from src.real_genome import (
    build_labeled_windows,
    canonical_kmer_tokens,
    merge_intervals,
    overlap_length,
)


def test_merge_intervals_merges_overlap_and_adjacency():
    assert merge_intervals([(5, 10), (1, 4), (3, 7), (10, 12)]) == [(1, 12)]


def test_overlap_length_counts_union_coverage():
    merged = merge_intervals([(0, 5), (3, 8), (12, 15)])
    assert overlap_length(4, 14, merged) == 6


def test_windows_label_only_high_purity_regions():
    seq = "A" * 300 + "C" * 300 + "G" * 300
    windows = build_labeled_windows(
        seq,
        cds_intervals=[(0, 300)],
        gene_intervals=[(0, 600)],
        window_size=300,
        purity=0.9,
        block_size=900,
    )
    assert [row["label"] for row in windows] == ["CDS", "intergenic"]
    assert windows[0]["group"] == windows[1]["group"]


def test_windows_reject_ambiguous_sequence():
    with pytest.raises(ValueError):
        build_labeled_windows("X" * 300, [], [], window_size=300)


def test_canonical_kmers_are_reverse_complement_invariant():
    sequence = "ACGAACT"
    complement = str.maketrans("ACGT", "TGCA")
    reverse_complement = sequence.translate(complement)[::-1]
    assert sorted(canonical_kmer_tokens(sequence, k=3)) == sorted(
        canonical_kmer_tokens(reverse_complement, k=3)
    )


def test_windows_do_not_cross_genomic_block_boundaries():
    sequence = "A" * 600
    windows = build_labeled_windows(
        sequence,
        cds_intervals=[(0, 600)],
        gene_intervals=[(0, 600)],
        window_size=300,
        block_size=450,
    )
    assert all(row["end"] <= ((row["group"] + 1) * 450) for row in windows)

def test_intergenic_purity_includes_exact_boundary():
    rows = build_labeled_windows(
        "A" * 300, [], [(0, 30)], window_size=300, purity=0.9
    )
    assert [row["label"] for row in rows] == ["intergenic"]
    assert build_labeled_windows("A" * 300, [], [(0, 31)], purity=0.9) == []
