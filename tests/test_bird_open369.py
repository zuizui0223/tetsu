import math
import unittest

from check_bird_open369 import classify, join_year, validate_geography


class FrozenBirdAnalysisTests(unittest.TestCase):
    def test_same_cell_outcome_and_effort_replace_only_taxon_fields(self):
        cell = {"key": [2, -3], "block": [0, -1], "trait_value": -0.6,
                "log_active_normal": 5.3, "coverage": 0.98}
        bird = {"known": 1, "total": 20, "observations": 22,
                "observers": 2, "mean": 3.0}
        rows, support = join_year([cell], {"2,-3": bird})
        self.assertEqual(rows[0]["key"], (2, -3))
        self.assertEqual(rows[0]["block"], (0, -1))
        self.assertEqual(rows[0]["log_active_normal"], 5.3)
        self.assertEqual(rows[0]["trait_value"], 3)
        self.assertEqual(rows[0]["coverage"], 0.05)
        self.assertEqual(rows[0]["log_observations"], math.log1p(22))
        self.assertEqual(rows[0]["log_observers"], math.log1p(2))
        self.assertEqual(support["original_quality_cells"], 0)
        self.assertFalse(support["missing_cells"])

    def test_missing_or_unmatched_cell_blocks_fit(self):
        cells = [{"key": [1, 1], "block": 0}, {"key": [2, 1], "block": 0}]
        bird = {"known": 0, "total": 0, "observations": 0, "observers": 0, "mean": None}
        rows, support = join_year(cells, {"1,1": bird})
        self.assertFalse(rows)
        self.assertEqual(support["missing_cells"], [[1, 1], [2, 1]])

    def test_identical_counts_do_not_hide_changed_cells(self):
        old = [{"key": [i, 0]} for i in range(369)]
        new = old[:-1] + [{"key": [999, 0]}]
        with self.assertRaises(ValueError):
            validate_geography({"2023": old, "2024": new})

    def test_positive_active_and_direct_differences_do_not_prove_exclusivity(self):
        positive = {"interval95_approx": [0.01, 0.2]}
        effects = {k: positive for k in ("active", "active_minus_inactive", "active_minus_road")}
        effects.update(inactive={"interval95_approx": [-0.11, 0.01]},
                       road={"interval95_approx": [-0.14, 0.0]})
        self.assertEqual(classify(effects)["strong_prediction_supported"], False)
        self.assertEqual(classify(effects)["relative_differences_supported"], True)
        effects["inactive"] = {"interval95_approx": [-0.11, -0.01]}
        self.assertTrue(classify(effects)["strong_prediction_supported"])


if __name__ == "__main__":
    unittest.main()
