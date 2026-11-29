"""Retrieve the published raw 2023 NABBP species-group subset deposited by Osterhaus et al."""
import argparse
import csv
import hashlib
import io
import json
import re
import sys
import zipfile
from pathlib import Path
from urllib.parse import urlencode, urlsplit
from urllib.request import Request, urlopen

DRYAD_DOI = "10.5061/dryad.xd2547dvt"
FILENAME = "Raw_BBL_Data.zip"
DRYAD_FILE = 4660372
DIRECT = f"https://datadryad.org/downloads/file_stream/{DRYAD_FILE}"
METADATA = f"https://datadryad.org/api/v2/files/{DRYAD_FILE}"
TITLE_TEXT = "migration speed, timing, and long-term shifts in age structure in north american passerines"
MB = 1024 * 1024
PUBLISHED_SIZE = 532610302
PUBLISHED_SHA256 = "1f2bb4d19074a2e67253d7d81225aab1f25eca442f3b2a3dd85b74355adb4669"
UNIVERSITY_URL = ("https://digitalcommons.nmsu.edu/cgi/viewcontent.cgi"
                  "?article=1000&context=biology-data&filename=1&type=additional")


def response(url):
    return urlopen(Request(url, headers={"User-Agent": "tetsu-ecology-research/1.0"}), timeout=90)


def metadata(url):
    with response(url) as stream:
        raw = stream.read(10 * MB + 1)
    if len(raw) > 10 * MB:
        raise ValueError("oversize metadata")
    return json.loads(raw)


def reason(error):
    if getattr(error, "code", None):
        return f"HTTP {error.code}"
    # Avoid signed redirect URLs in the aggregate report.
    return error.args[0][:180] if isinstance(error, ValueError) and isinstance(error.args[0], str) else type(error).__name__


def dryad_source():
    file = metadata(METADATA)
    if file.get("path") != FILENAME or not file.get("digest") or not file.get("size"):
        raise ValueError("Dryad file metadata mismatch")
    return DIRECT, int(file["size"]), file["digestType"], file["digest"]


def university_source():
    # Raw Bird Banding Lab Data on the authors' institutional landing page.
    return UNIVERSITY_URL, PUBLISHED_SIZE, "sha256", PUBLISHED_SHA256


def zenodo_source():
    searches = [f'"{DRYAD_DOI}"', f'title:"{TITLE_TEXT}"']
    for query in searches:
        data = metadata("https://zenodo.org/api/records?" + urlencode({"q": query, "size": 25}))
        for hit in data["hits"]["hits"]:
            meta = hit["metadata"]
            if TITLE_TEXT not in meta.get("title", "").lower():
                continue
            if DRYAD_DOI not in json.dumps(meta).lower():
                continue
            for file in hit.get("files", []):
                if file["key"] == FILENAME:
                    alg, digest = file["checksum"].split(":", 1)
                    url = file["links"].get("content") or file["links"]["self"]
                    if urlsplit(url).hostname != "zenodo.org":
                        raise ValueError("unexpected Zenodo URL")
                    return url, int(file["size"]), alg, digest
    raise ValueError("no matching public preservation copy with raw file found")


def retrieve(source, target, report):
    url, size, alg, expected = source
    alg = alg.lower().replace("-", "")
    if alg not in {"md5", "sha256", "sha1", "sha512"}:
        raise ValueError("unsupported published digest")
    if not 0 < size <= 1_000_000_000:
        raise ValueError("archive size inconsistent with published subset")
    report.update(bytes_expected=size, published_digest=f"{alg}:{expected}")
    checksum = hashlib.new(alg)
    sha256 = hashlib.sha256()
    count = 0
    with response(url) as stream, target.open("wb") as writer:
        for part in iter(lambda: stream.read(MB), b""):
            count += len(part)
            if count > size:
                raise ValueError("archive exceeds listed size")
            writer.write(part)
            checksum.update(part)
            sha256.update(part)
    if count != PUBLISHED_SIZE or sha256.hexdigest() != PUBLISHED_SHA256 or count != size or checksum.hexdigest().lower() != expected.lower():
        raise ValueError("archive size or digest mismatch")
    if not zipfile.is_zipfile(target):
        raise ValueError("file is not ZIP")
    report.update(bytes_verified=count, sha256=sha256.hexdigest())


def inspect_archive(path):
    members = []
    with zipfile.ZipFile(path) as archive:
        for member in archive.infolist():
            if "__MACOSX" in member.filename.split("/"):
                continue
            name = member.filename.rsplit("/", 1)[-1]
            if not re.fullmatch(r"NABBP_2023_grp_\d+\.csv", name, re.I):
                continue
            with archive.open(member) as data:
                header = data.readline(32768).decode("utf-8-sig").strip()
            members.append({"name": name, "bytes": member.file_size, "header": next(csv.reader(io.StringIO(header)))})
    if not members:
        raise ValueError("no 2023 NABBP group CSVs in archive")
    return members


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", type=Path, required=True)
    p.add_argument("--receipt", type=Path, required=True)
    args = p.parse_args()
    for path in (args.archive, args.receipt):
        path.parent.mkdir(parents=True, exist_ok=True)
    report = {"doi": DRYAD_DOI, "source_file": FILENAME, "dryad_file_id": DRYAD_FILE, "attempts": []}
    for name, source_fn in (("Dryad public file", dryad_source), ("NMSU institutional deposit", university_source),
                            ("Zenodo preservation copy", zenodo_source)):
        step = {"route": name}
        report["attempts"].append(step)
        try:
            retrieve(source_fn(), args.archive, step)
            report["members"] = inspect_archive(args.archive)
            report["status"] = "raw archive verified"
            break
        except (OSError, ValueError, KeyError, zipfile.BadZipFile) as error:
            step["error"] = reason(error)
            args.archive.unlink(missing_ok=True)
    else:
        report["status"] = "source unavailable"
    args.receipt.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({k: v for k, v in report.items() if k != "members"}), flush=True)
    if report.get("members"):
        print("NABBP public groups:", len(report["members"]), "First header:", report["members"][0]["header"])
    return int(report["status"] != "raw archive verified")


if __name__ == "__main__":
    sys.exit(main())
