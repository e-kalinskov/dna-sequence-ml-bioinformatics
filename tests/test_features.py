import unittest

from src.features import calculate_gc_content, generate_kmers


class TestDNAFeatures(unittest.TestCase):
    def test_gc_content(self):
        self.assertAlmostEqual(calculate_gc_content("AAGC"), 0.5)

    def test_gc_content_ignores_ambiguous_n(self):
        self.assertAlmostEqual(calculate_gc_content("AANGC"), 0.5)

    def test_gc_content_rejects_all_ambiguous_sequence(self):
        with self.assertRaises(ValueError):
            calculate_gc_content("NNN")

    def test_kmer_generation(self):
        self.assertEqual(
            generate_kmers("ATGCGT", k=3),
            ["ATG", "TGC", "GCG", "CGT"],
        )

    def test_kmers_skip_windows_with_n(self):
        self.assertEqual(generate_kmers("ATNGC", k=2), ["AT", "GC"])

    def test_kmer_length_must_be_positive(self):
        with self.assertRaises(ValueError):
            generate_kmers("ATGC", k=0)

    def test_invalid_symbols_are_rejected(self):
        with self.assertRaises(ValueError):
            generate_kmers("ATGX", k=2)


if __name__ == "__main__":
    unittest.main()
