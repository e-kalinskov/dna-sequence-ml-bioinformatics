"""Offline checks for split integrity, exact-source matching and fixed transfer."""

import unittest
from unittest.mock import patch

import pandas as pd

from src.evaluation import make_models
from src.validation import (
    exact_source_match_mask,
    exact_window_overlap,
    external_validation,
    repeated_grouped_validation,
    score_predictions,
    select_grouped_holdout,
)


def toy_models():
    models = make_models()
    models["kmer_random_forest"].set_params(classifier__n_estimators=5)
    return models


class TestValidation(unittest.TestCase):
    def setUp(self):
        self.frame = pd.DataFrame({
            "sequence": ["AAAAAC", "GGGGGT", "AAAATC", "GGGGCT"] * 10,
            "label": ["intergenic", "CDS", "intergenic", "CDS"] * 10,
            "group": [g for g in range(10) for _ in range(4)],
        })

    def test_group_disjointness_and_reproducibility(self):
        train, test = select_grouped_holdout(self.frame, 42)
        other_train, other_test = select_grouped_holdout(self.frame, 42)
        self.assertEqual(train.tolist(), other_train.tolist())
        self.assertEqual(test.tolist(), other_test.tolist())
        self.assertFalse(set(self.frame.iloc[train]["group"]) & set(self.frame.iloc[test]["group"]))
        with patch("src.evaluation.make_models", side_effect=toy_models):
            report = repeated_grouped_validation(self.frame, seeds=(42, 43))
        self.assertEqual(len(report["runs"]), 2)
        self.assertEqual(report["summary"]["majority"]["balanced_accuracy"]["mean"], 0.5)
        with self.assertRaises(ValueError):
            repeated_grouped_validation(self.frame, seeds=(42, 42))

    def test_exact_source_not_limited_to_grid(self):
        # Forward at a nonzero offset, reverse-complement match, circular wrap,
        # and a sequence not present in the source on either strand.
        self.assertEqual(exact_source_match_mask(["AAC", "GTT", "TGG", "CCC"],
                                                 "GGAACT").tolist(),
                         [True, True, True, False])
        self.assertEqual(exact_source_match_mask(["TGG"], "GGAACT", circular=False).tolist(), [False])
        train = pd.DataFrame({"sequence": ["AAC"], "label": ["CDS"]})
        test = pd.DataFrame({"sequence": ["GTT", "CCC"], "label": ["CDS", "intergenic"]})
        self.assertEqual(exact_window_overlap(train, test), {"CDS": 1, "intergenic": 0})

    def test_external_training_and_subset(self):
        target = pd.DataFrame({"sequence": ["AAAAAC", "GGGGGT", "ACACAC", "TGTGTG"],
                               "label": ["intergenic", "CDS", "intergenic", "CDS"]})
        models = toy_models()
        for model in models.values():
            original_fit = model.fit
            def source_only_fit(x, y, fit=original_fit):
                self.assertEqual(len(x), len(self.frame))
                self.assertEqual(x.tolist(), self.frame["sequence"].tolist())
                return fit(x, y)
            model.fit = source_only_fit
        with patch("src.validation.make_models", return_value=models):
            result = external_validation(self.frame, "AAAAACGGGGGTAAAATCGGGGCT", {"toy": target})
        report = result["targets"]["toy"]
        self.assertEqual(report["exact_source_match_counts"], {"CDS": 1, "intergenic": 1})
        self.assertEqual(report["no_exact_source_match"]["n_windows"], 2)
        for model in report["models"].values():
            self.assertEqual(sum(sum(row) for row in model["all_windows"]["confusion_matrix"]), 4)
            self.assertEqual(sum(sum(row) for row in model["no_exact_source_match"]["confusion_matrix"]), 2)

    def test_undefined_metrics(self):
        self.assertIsNone(score_predictions([], [], []))
        metrics = score_predictions(["CDS"], ["CDS"], [0.1])
        self.assertIsNone(metrics["intergenic_average_precision"])
        self.assertIsNone(metrics["balanced_accuracy"])
