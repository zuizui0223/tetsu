import io
import pathlib
import sys
import tempfile
import unittest
import zipfile

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "scripts"))
import audit_BBL_rail_movement_support as intake


class ReleaseTests(unittest.TestCase):
    def test_official_census_and_fields(self):
        fields = intake.release_fields(intake.PINNED_XML.read_bytes())
        self.assertEqual(len(fields), 29)
        self.assertEqual(len(intake.EXPECTED), 57)
        self.assertIn("RECORD_SOURCE", fields)

    def test_extract_only_documented_groups_from_packaged_release(self):
        fields = intake.release_fields(intake.PINNED_XML.read_bytes())
        header = (",".join(fields) + "\n").encode()
        with tempfile.TemporaryDirectory() as temp:
            archive = pathlib.Path(temp) / "input.zip"
            with zipfile.ZipFile(archive, "w") as z:
                z.writestr("files/NABBP_2026_grp_01.csv", header)
                z.writestr("files/lookups/species.csv", "A,B\n")
            with zipfile.ZipFile(pathlib.Path(temp) / "output.zip", "w") as dest:
                seen = {}
                intake.unpack(archive, dest, fields, seen, where="test archive")
                self.assertEqual(sorted(seen), ["NABBP_2026_grp_01.csv"])
                self.assertEqual(seen["NABBP_2026_grp_01.csv"]["bytes"], len(header))
                with self.assertRaisesRegex(ValueError, "missing"):
                    intake.check_census(seen)
                with self.assertRaisesRegex(ValueError, "duplicate"):
                    intake.unpack(archive, dest, fields, seen, where="duplicate")

    def test_html_and_wrong_group_headers_do_not_become_rows(self):
        fields = intake.release_fields(intake.PINNED_XML.read_bytes())
        with tempfile.TemporaryDirectory() as temp:
            with zipfile.ZipFile(pathlib.Path(temp) / "out.zip", "w") as dest:
                with self.assertRaisesRegex(ValueError, "header"):
                    intake.write_csv(io.BytesIO(b"<html>restricted</html>"), dest, fields,
                                     {}, "NABBP_2026_grp_01.csv", "official route")


if __name__ == "__main__":
    unittest.main()
