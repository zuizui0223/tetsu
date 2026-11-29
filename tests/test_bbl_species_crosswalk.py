from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from bbl_species_crosswalk import parse_species_html, species_number


class CrosswalkTest(unittest.TestCase):
    def test_number(self):
        for value in ("0010", "10", 10, "10.0"):
            self.assertEqual(species_number(value), "0010")
        for value in ("1.1", "", "A001", "10000", "1e2", None):
            self.assertIsNone(species_number(value))

    def test_mappings_and_exclusions(self):
        # A reordered source table, a nested label, and an unrelated leading table.
        html = """<table><tr><td>Navigation</td></tr></table>
        <table><tr><th>Common Name</th><th>Scientific Name</th><th>Species Number</th></tr>
        <tr><td>Western Grebe</td><td><em>Aechmophorus occidentalis</em></td><td>0010</td></tr>
        <tr><td>Western/Clark's Grebe</td><td></td><td>0012</td></tr>
        <tr><td>California Black Rail</td><td>Laterallus jamaicensis coturniculus</td><td>2164</td></tr>
        <tr><td>Unknown</td><td>Gavia sp.</td><td>9990</td></tr>
        <tr><td>Conflict</td><td>Gavia immer</td><td>0070</td></tr>
        <tr><td>Conflict</td><td>Gavia arctica</td><td>0070</td></tr></table>"""
        mapping, counts = parse_species_html(html)
        self.assertEqual(mapping, {"0010": "Aechmophorus occidentalis"})
        self.assertEqual(counts["distinct_species_numbers"], 5)
        self.assertEqual(counts["conflicting_codes"], 1)
        self.assertEqual(counts["excluded_unresolved_codes"], 3)

    def test_absent_or_unfinished_table(self):
        for html in ("<p>Temporarily unavailable</p>", "<table><tr><th>Species Number</th><th>Scientific Name</th><th>Common Name</th></tr>"):
            with self.assertRaises(ValueError):
                parse_species_html(html)
