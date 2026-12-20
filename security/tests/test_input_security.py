import pytest

from security.scanners.input_security import (
    safe_child_path,
    validate_fasta,
    validate_gff3_line,
)


def test_safe_child_path_accepts_child(tmp_path):
    assert safe_child_path(tmp_path, "sample.fa").parent == tmp_path.resolve()


def test_safe_child_path_rejects_traversal(tmp_path):
    with pytest.raises(ValueError):
        safe_child_path(tmp_path, "../outside.txt")


def test_fasta_validation():
    assert validate_fasta(">seq1\nACGTN\n") == {"records": 1, "bases": 5}


def test_fasta_rejects_invalid_alphabet():
    with pytest.raises(ValueError):
        validate_fasta(">seq1\nACGTX\n")


def test_gff3_validation():
    assert validate_gff3_line("chr1\tRefSeq\tgene\t1\t10\t.\t+\t.\tID=x")


def test_gff3_rejects_invalid_coordinates():
    with pytest.raises(ValueError):
        validate_gff3_line("chr1\tRefSeq\tgene\t0\t10\t.\t+\t.\tID=x")
