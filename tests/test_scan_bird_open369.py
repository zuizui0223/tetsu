import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import scan_bird_open369 as scanner


class BirdOpennessSourceTests(unittest.TestCase):
    def test_known_all_habitat_classes_without_hwi_or_migration(self):
        rows = [
            {"Species1": name, "Habitat.Density": code}
            for name, code in [
                ("one", "1"), ("two", "2.0"), ("three", 3),
                ("missing", "NA"), ("bad", 4), ("ambiguous", 2),
            ]
        ]
        names = {row["Species1"]: [i] for i, row in enumerate(rows)}
        names["ambiguous"] = [44, 45]
        self.assertEqual(scanner.match_density(rows, names, str.lower), {0: 1, 1: 2, 2: 3})

    def test_species_equal_with_missing_taxa_and_no_observer_identity_export(self):
        # Eleven records of four distinct species. The closed-habitat species
        # can recur arbitrarily often without influencing the trait mean.
        keys = [(16, -2), (17, -2)]
        censuses = {"2023": {keys[0]: [11, {1, 2, 3, 4}, {901, 902}]}, "2024": {}}
        out = scanner.summarize(censuses, keys, {1: 1, 2: 2, 3: 3})
        self.assertEqual(out["2023"]["16,-2"], {
            "known": 3, "total": 4, "observations": 11, "observers": 2, "mean": 2.0,
        })
        empty = {"known": 0, "total": 0, "observations": 0, "observers": 0, "mean": None}
        self.assertEqual(out["2023"]["17,-2"], empty)
        self.assertEqual(out["2024"], {"16,-2": empty, "17,-2": empty})

    def test_all_unknown_is_missing_not_intermediate(self):
        censuses = {"2023": {(4, 7): [1, {75}, set()]}, "2024": {}}
        row = scanner.summarize(censuses, [(4, 7)], {})["2023"]["4,7"]
        self.assertEqual((row["total"], row["known"], row["observers"], row["mean"]), (1, 0, 0, None))

    def test_refuse_wrong_or_nonunique_design(self):
        design = {"keys": [[i, -1] for i in range(369)]}
        self.assertEqual(scanner.design_keys(design)[-1], (368, -1))
        for keys in (design["keys"][:-1], design["keys"][:-1] + [[0, -1]],
                     design["keys"][:-1] + [[368.1, -1]]):
            with self.assertRaises(ValueError):
                scanner.design_keys({"keys": keys})


if __name__ == "__main__":
    unittest.main()
