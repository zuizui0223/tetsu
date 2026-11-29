import gzip
import hashlib
import io
import json
import sys
import tarfile
import tempfile
import unittest
import zlib
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import prepare_open369_october as prep


class OctoberRestoreTests(unittest.TestCase):
    def archive(self, files):
        buffer = io.BytesIO()
        with tarfile.open(fileobj=buffer, mode="w:gz") as tar:
            for name, data in files:
                info = tarfile.TarInfo(prep.RELEASE + "/" + name)
                info.size = len(data)
                tar.addfile(info, io.BytesIO(data))
        buffer.seek(0)
        return buffer

    def test_only_exact_dated_members_and_frozen_hashes(self):
        data = b"a\tb\n11\t12\n" * 456
        compressed = zlib.compress(data, level=6, wbits=31)
        expected = {name: (len(compressed), hashlib.sha256(compressed).hexdigest())
                    for name in ("observations.csv", "taxa.csv")}
        archive = self.archive([("photos.csv", b"unused"), ("observations.csv", data), ("taxa.csv", data)])
        with tempfile.TemporaryDirectory() as tmp:
            prep.extract(archive, Path(tmp), expected, None)
            self.assertEqual((Path(tmp) / "observations.csv.gz").read_bytes(), compressed)
            self.assertEqual(gzip.decompress((Path(tmp) / "taxa.csv.gz").read_bytes()), data)
            self.assertFalse((Path(tmp) / "photos.csv").exists())

    def test_reject_missing_and_mismatched_members(self):
        for archive, expected in [
            ([], {"observations.csv": (3, "bad")}),
            ([("taxa.csv", b"taxon")], {"taxa.csv": (3, "bad")}),
        ]:
            with self.subTest(archive=archive), tempfile.TemporaryDirectory() as tmp:
                with self.assertRaises(ValueError):
                    prep.extract(self.archive(archive), Path(tmp), expected, None)
                self.assertFalse(any(Path(tmp).glob("*.gz")))

    def test_metadata_probe_compares_actual_gzip_bytes(self):
        import random
        rng = random.Random(29)
        data = b"".join((str(rng.random()) + "\n").encode() for _ in range(100000))
        original = zlib.compress(data, level=6, wbits=31)[:100000]
        self.assertTrue(prep.matches_prefix(original, None))
        level1 = zlib.compress(data, level=1, wbits=31)[:100000]
        self.assertFalse(prep.matches_prefix(level1, None))


if __name__ == "__main__":
    unittest.main()
