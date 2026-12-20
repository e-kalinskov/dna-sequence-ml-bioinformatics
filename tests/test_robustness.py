"""Offline tests of the perturbation protocol; no biological inference."""

import unittest
from unittest.mock import patch

import numpy as np
import pandas as pd

from src.evaluation import make_models
from src.robustness import evaluate_robustness, perturb, reverse_complement, substitute


class TestRobustness(unittest.TestCase):
    def test_exact_distinct_substitutions(self):
        seq = "ACGT" * 75
        for count in (0, 1, 3, 30, 300):
            edited = substitute(seq, count, np.random.default_rng(42))
            self.assertEqual(len(edited), len(seq))
            self.assertEqual(sum(a != b for a, b in zip(seq, edited)), count)
            self.assertLessEqual(set(edited), set("ACGT"))

    def test_reproducibility_and_invalid_inputs(self):
        seqs = ["ACGT" * 5, "ACGT" * 5]
        self.assertEqual(perturb(seqs, 3, 42), perturb(seqs, 3, 42))
        self.assertEqual(perturb(seqs, 0, 42), seqs)
        for seq, n in [("ACNT", 1), ("ACGT", 5), ("ACGT", -1), ("ACGT", 1.5)]:
            with self.assertRaises((ValueError, TypeError)):
                substitute(seq, n, np.random.default_rng(42))
        self.assertEqual(reverse_complement("AACG"), "CGTT")

    def test_group_disjointness_and_shared_noise(self):
        frame = pd.DataFrame({
            "sequence": ["AAAAAC", "GGGGGT", "AAAATC", "GGGGCT"] * 2,
            "label": ["intergenic", "CDS", "intergenic", "CDS"] * 2,
            "group": [0] * 4 + [1] * 4,
        })
        # Avoid fitting a full 300-tree model in this small protocol test.
        def smaller_models():
            models = make_models()
            models["kmer_random_forest"].set_params(classifier__n_estimators=5)
            return models
        with patch("src.robustness.make_models", side_effect=smaller_models):
            results = evaluate_robustness(frame, list(range(4)), list(range(4, 8)),
                                          counts=(0, 1), repeats=2, augmentation_count=1)
        self.assertIn("kmer_logistic_augmented", results)
        seeds = results["majority"]["substitution_levels"][1]["seeds"]
        for report in results.values():
            self.assertEqual(report["clean"]["prediction_flip_rate"], 0)
            self.assertEqual(report["reverse_complement_control"]["prediction_flip_rate"], 0)
            self.assertAlmostEqual(report["reverse_complement_control"][
                "max_absolute_score_difference"], 0)
            levels = report["substitution_levels"]
            self.assertEqual(levels[0]["trials"][0], report["clean"])
            self.assertEqual(levels[1]["seeds"], seeds)
            self.assertEqual(len(levels[1]["trials"]), 2)
            for trial in levels[1]["trials"]:
                self.assertEqual(sum(sum(row) for row in trial["confusion_matrix"]), 4)
        self.assertEqual(results["majority"]["substitution_levels"][1]["summary"][
            "prediction_flip_rate"]["mean"], 0)
        with self.assertRaisesRegex(ValueError, "overlap"):
            evaluate_robustness(frame, [0, 1], [2, 3], counts=(0, 1))
