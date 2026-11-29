import csv
import datetime as dt
import io
import json
import pathlib
import sys
import tempfile
import unittest
import zipfile

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "scripts"))
import audit_bbl_event_pairs as bbl

HEADER = "BAND ORIGINAL_BAND EVENT_TYPE EVENT_DATE EVENT_DAY EVENT_MONTH EVENT_YEAR SPECIES_ID LAT_DD LON_DD COORD_PREC HOW_OBTAINED RECORD_SOURCE".split()
A, B = "AAAAAAAAAAA1", "BBBBBBBBBBB2"

def row(key, kind, date, lon, *, band=None, species="0010", how="66", precision="0"):
    month, day, year = date.split("/")
    return [band or key, key, kind, date, day, month, year, species, "40", str(lon), precision, how, kind]

class PairsTest(unittest.TestCase):
    def run_rows(self, groups, **kwargs):
        with tempfile.TemporaryDirectory() as folder:
            archive = pathlib.Path(folder) / "archive.zip"
            with zipfile.ZipFile(archive, "w") as z:
                for n, rows in groups.items():
                    stream = io.StringIO()
                    writer = csv.writer(stream)
                    writer.writerow(HEADER)
                    writer.writerows(rows)
                    z.writestr(f"Raw_BBL_Data/NABBP_2023_grp_{n}.csv", stream.getvalue())
            flags = {name: set() for name in ("active_normal", "inactive_normal")}
            west = bbl.grid_cell("-75", "40", "0")
            east = bbl.grid_cell("-73", "40", "0")
            self.assertEqual(abs(west[0] - east[0]), 1)
            self.assertEqual(west[0]//5, east[0]//5)
            flags["active_normal"].add(tuple(sorted((west, east))))
            return bbl.audit([archive], flags, {"0010": ("Genus species", "low")}, **kwargs)

    def test_pair_joins_across_groups_replacement_and_counts_once(self):
        r = self.run_rows({25:[row(A, "E", "01/04/2020", -73, band=B), row(A, "E", "01/04/2020", -73, band=B)],
                           24:[row(A, "B", "01/02/2020", -75), row(A, "E", "01/03/2020", -75),
                               row(A, "E", "01/05/2020", -73)]})
        self.assertEqual(r["qa"]["adjacent_individuals"], 1)
        s = [s for s in r["support"] if s["individuals"]]
        self.assertEqual(s, [dict(HWI="low", crossing="active_only", individuals=1, species=1, blocks=1)])
        self.assertNotIn(A, json.dumps(r))
        self.assertEqual(r["found_groups"], [24,25])
        self.assertTrue(r["partial_release"])

    def test_conflicting_species_and_ambiguous_bandings_do_not_count(self):
        r = self.run_rows({24:[
            row(A,"B","01/01/2020",-75), row(A,"E","01/02/2020",-73,species="0011"),
            row(B,"B","01/01/2019",-75), row(B,"B","01/01/2020",-75), row(B,"E","01/02/2020",-73)]})
        self.assertEqual(r["qa"]["adjacent_individuals"],0)

    def test_method_date_precision_and_thresholds(self):
        r = self.run_rows({24:[row(A,"B","01/01/2020",-75),
                              row(A,"E","01/01/2020",-73),
                              row(A,"E","01/05/2020",-73,how="01"),
                              row(A,"E","01/05/2020",-73,precision="7"),
                              row(A,"E","02/31/2020",-73),
                              row(A,"E","01/01/2021",-73)]})
        self.assertEqual(r["qa"]["adjacent_individuals"],0)
        self.assertEqual(r["by_group"][24]["inexact_or_inconsistent_date"],1)
        self.assertEqual(r["by_group"][24]["unresolved_encounter_cell"],1)
        self.assertEqual(r["by_group"][24]["eligible_encounter_rows"],2)
        self.assertIsNone(bbl.grid_cell("nan","40","0"))
        self.assertIsNone(bbl.grid_cell("-75","40","1.5"))

    def test_earliest_adjacent_tie_excludes_both_destinations(self):
        r = self.run_rows({24:[row(A,"B","01/01/2020",-75),
                              row(A,"E","01/02/2020",-73),
                              row(A,"E","01/02/2020",-77),
                              row(A,"E","01/03/2020",-73)]})
        self.assertEqual(r["qa"]["conflicting_first_adjacent_destinations"],1)
        self.assertEqual(r["qa"]["adjacent_individuals"],0)

    def test_only_original_banding_may_supply_origin(self):
        r = self.run_rows({24:[row(A,"B","01/01/2020",-75,band=B),
                              row(A,"E","01/02/2020",-73,band=B)]})
        self.assertEqual(r["qa"]["missing_original_banding"],1)
        self.assertEqual(r["qa"]["adjacent_individuals"],0)

    def test_unknown_event_schema_fails_closed(self):
        with self.assertRaisesRegex(ValueError, "event type"):
            self.run_rows({24:[row(A,"R","01/01/2020",-75)]})

if __name__ == "__main__":
    unittest.main()
