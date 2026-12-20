import pytest

from src.real_genome import build_labeled_windows, merge_intervals, overlap_length  # noqa: I001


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
