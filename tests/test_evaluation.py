"""Small offline checks for the grouped comparison."""

import unittest

import pandas as pd

from src.evaluation import evaluate_models, gc_features


class TestEvaluation(unittest.TestCase):
    def setUp(self):
        # Artificial sequences exercise the evaluation code, not biology.
        self.frame = pd.DataFrame({
            "sequence": ["AAAAAC", "GGGGGT", "AAAATC", "GGGGCT"] * 2,
            "label": ["intergenic", "CDS", "intergenic", "CDS"] * 2,
            "group": [0] * 4 + [1] * 4,
        })

    def test_gc_shape(self):
        self.assertEqual(gc_features(["AGCT", "AAAA"]).tolist(), [[0.5], [0.0]])

    def test_same_holdout_for_all_models(self):
        results = evaluate_models(self.frame, list(range(4)), list(range(4, 8)))
        self.assertEqual(set(results), {
            "majority", "gc_logistic", "kmer_logistic", "kmer_random_forest"
        })
        self.assertEqual(results["majority"]["balanced_accuracy"], 0.5)
        self.assertEqual(results["majority"]["intergenic_average_precision"], 0.5)
        for report in results.values():
            self.assertEqual(sum(sum(row) for row in report["confusion_matrix"]), 4)
            self.assertTrue(0 <= report["intergenic_average_precision"] <= 1)

    def test_overlapping_groups_rejected(self):
        with self.assertRaisesRegex(ValueError, "overlap"):
            evaluate_models(self.frame, [0, 1], [2, 3])
