#!/usr/bin/env python3
"""Acquire the DOI-pinned, national NABBP event census and audit observed endpoints."""
import argparse
import csv
import gzip
import hashlib
import json
import pathlib
import sys
import tempfile
import unittest
import zipfile
from urllib.parse import urlencode, urljoin, urlsplit
from urllib.request import Request, urlopen
from xml.etree import ElementTree

from audit_bbl_event_pairs import REQUIRED, WIDTH, audit, load_traits
from bbl_release_catalogue import ATTACHMENTS, DOI, FGDC, ITEM

ROOT = pathlib.Path(__file__).resolve().parents[1]
PINNED_XML = ROOT / "data/railstatus/bbl_2026_published_metadata.xml"
FGDC_SHA = "1ced58910217497ad9808234fbfef371f3777dfce7c824e00b613dffb684b3b8"
TITLE = "North American Bird Banding Program Dataset 1960-2026 retrieved 2026-07-15"
SB = "https://www.sciencebase.gov/catalog/"
AV = ("https://raw.githubusercontent.com/BrentPease1/alan/"
      "34baf9b9241d3c2d55b92287412294cc128b0f72/data/traits/avonet.csv")
EXPECTED = {f"NABBP_2026_grp_{i:02d}.csv" for i in range(1, 58)}
CHUNK = 1024 * 1024


def opened(url):
    return urlopen(Request(url, headers={"User-Agent":"tetsu-ecology-research/1.0"}), timeout=120)


def problem(error):
    # HTTP error strings can contain temporary signed URLs. Never persist them.
    if isinstance(error, (ValueError, zipfile.BadZipFile, ElementTree.ParseError)):
        return {"type":type(error).__name__, "reason":str(error)[:300]}
    return {"type":type(error).__name__, "http_status":getattr(error, "code", None)}


def small(url, cap=20_000_000):
    with opened(url) as response:
        raw = response.read(cap + 1)
    if len(raw) > cap:
        raise ValueError("oversized metadata or ancillary source")
    return raw


def release_fields(raw):
    if hashlib.sha256(raw).hexdigest() != FGDC_SHA:
        raise ValueError("release metadata differs from verified FGDC snapshot")
    root = ElementTree.fromstring(raw)
    fields = [e.text for e in root.findall(".//eainfo/detailed/attr/attrlabl")]
    overview = root.findtext(".//eainfo/overview/eaover", "")
    if (root.findtext(".//idinfo/citation/citeinfo/title") != TITLE or
            DOI.encode() not in raw or len(set(fields)) != 29 or
            not set(REQUIRED) <= set(fields) or not all(
                text in overview for text in ("57 .csv files", "NABBP_2026_grp_01.csv", "NABBP_2026_grp_57.csv"))):
        raise ValueError("pinned release or schema identification failed")
    return fields


def save_metadata(target, report):
    # Keep the independently acquired, byte-identical distribution record
    # available even if either of the live USGS services is temporarily down.
    raw = PINNED_XML.read_bytes()
    fields = release_fields(raw)
    target.write_bytes(raw)
    receipt = dict(url=FGDC, sha256=FGDC_SHA, bytes=len(raw), attributes=fields,
                   expected_groups=57, source="verified USGS metadata snapshot")
    try:
        live = small(FGDC)
        release_fields(live)
        receipt["live_verification"] = "byte-identical"
    except (OSError, ValueError, ElementTree.ParseError) as err:
        receipt["live_verification"] = problem(err)
    report["published_metadata"] = receipt
    return fields


def catalog_resources():
    url = SB + "item/" + ITEM + "?format=json"
    root = json.loads(small(url))
    if root.get("id") != ITEM or root.get("title","").strip() != TITLE:
        raise ValueError("ScienceBase item differs from pinned item")
    items = [root]
    if root.get("hasChildren"):
        children = json.loads(small(SB + "items?" + urlencode({"parentId":ITEM, "format":"json","max":1000})))
        batch = children["items"]
        if len(batch) != int(children.get("total", len(batch))) or len(batch) >= 1000:
            raise ValueError("incomplete catalog listing")
        for child in batch:
            child_id = child["id"]
            if len(child_id) != 24 or any(ch not in "0123456789abcdef" for ch in child_id):
                raise ValueError("malformed ScienceBase child ID")
            obj = json.loads(small(SB + "item/" + child_id + "?format=json"))
            if obj.get("id") != child_id:
                raise ValueError("ScienceBase child mismatch")
            items.append(obj)
    out = []
    for obj in items:
        for f in obj.get("files", []):
            name = pathlib.PurePosixPath(f["name"]).name
            lower = name.lower()
            if name not in EXPECTED and not (lower.endswith(".csv.gz") and name[:-3] in EXPECTED):
                if not lower.endswith(".zip") or any(s in lower for s in ("lookup","readme","metadata")):
                    continue
            default = SB + "file/get/" + obj["id"] + "?" + urlencode({"name":name})
            url = urljoin(SB, f.get("downloadUri") or f.get("url") or default)
            parts = urlsplit(url)
            host = parts.hostname or ""
            if parts.scheme != "https" or not any(host == domain or host.endswith("." + domain)
                    for domain in ("usgs.gov","sciencebase.gov","amazonaws.com")):
                url = default
            out.append({"name":name, "url":url, "size":f.get("size"), "checksum":f.get("checksum")})
    return out


def write_csv(stream, dest, fields, seen, name, where):
    if name not in EXPECTED or name in seen:
        raise ValueError("unexpected or duplicate group in " + where + ": " + name)
    first = stream.readline(65_536)
    try:
        header = next(csv.reader([first.decode("utf-8-sig").strip()]))
    except (ValueError, StopIteration, csv.Error):
        header = []
    if len(header) != len(fields) or set(header) != set(fields):
        raise ValueError("CSV header differs from published 29 columns in " + name)
    digest = hashlib.sha256(first)
    size = len(first)
    with dest.open(name, "w", force_zip64=True) as f:
        f.write(first)
        for chunk in iter(lambda:stream.read(CHUNK), b""):
            size += len(chunk)
            digest.update(chunk)
            f.write(chunk)
    seen[name] = {"bytes":size, "sha256":digest.hexdigest(), "source":where}


def unpack(path, dest, fields, seen, where):
    with zipfile.ZipFile(path) as incoming:
        for entry in incoming.infolist():
            p = pathlib.PurePosixPath(entry.filename)
            if entry.is_dir() or "__MACOSX" in p.parts or p.name not in EXPECTED:
                continue
            with incoming.open(entry) as f:
                write_csv(f, dest, fields, seen, p.name, where)


def check_census(seen):
    missing = EXPECTED.difference(seen)
    if missing or len(seen) != 57:
        raise ValueError(f"national census incomplete: missing {len(missing)} of 57 groups")


def download_resource(resource, local):
    digest = hashlib.sha256()
    spec = resource.get("checksum")
    checksum, digest_type = None, ""
    if isinstance(spec, dict):
        digest_type = str(spec.get("type", "")).lower().replace("-", "")
        if digest_type in {"md5","sha1","sha256"} and spec.get("value"):
            checksum = hashlib.new(digest_type)
    with opened(resource["url"]) as response, local.open("wb") as dest:
        if response.headers.get_content_type() == "text/html":
            raise ValueError("file service returned HTML for " + resource["name"])
        for chunk in iter(lambda:response.read(CHUNK), b""):
            dest.write(chunk)
            digest.update(chunk)
            if checksum:
                checksum.update(chunk)
    size = local.stat().st_size
    if resource.get("size") is not None and int(resource["size"]) >= 0 and size != int(resource["size"]):
        raise ValueError("file size differs from ScienceBase listing")
    if checksum and checksum.hexdigest().lower() != spec["value"].lower():
        raise ValueError("file checksum differs from ScienceBase listing")
    return dict(name=resource["name"], bytes=size, sha256=digest.hexdigest(),
                publisher_checksum_verified=bool(checksum))


def collect(folder, fields, report):
    try:
        resources = catalog_resources()
        report["catalogued_files"] = [r["name"] for r in resources]
    except (OSError, ValueError, KeyError) as err:
        report["catalogue_error"] = problem(err)
        resources = []
    seen = report["verified_group_files"]
    archive = folder / "national.zip"
    local = folder / "one_attachment"
    with zipfile.ZipFile(archive, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=1) as dest:
        for resource in resources:
            name = resource["name"]
            if name in seen or name.removesuffix(".gz") in seen:
                continue
            # Download only one raw attachment at a time. Repack verified CSVs
            # and discard each original file before opening the next.
            try:
                receipt = download_resource(resource, local)
            except (OSError, ValueError) as err:
                report["catalogued_resource_errors"].append({"name":name, **problem(err)})
                break
            try:
                if name.lower().endswith(".zip"):
                    unpack(local, dest, fields, seen, name)
                elif name.lower().endswith(".gz"):
                    with gzip.open(local,"rb") as f:
                        write_csv(f, dest, fields, seen, name[:-3], name)
                else:
                    with local.open("rb") as f:
                        write_csv(f, dest, fields, seen, name, name)
                report["resource_receipts"].append(receipt)
            finally:
                local.unlink(missing_ok=True)
            if set(seen) == EXPECTED:
                break
        # If no working manifest is available, first test group 01 via the
        # publisher's named-attachment endpoint. Stop at the first error.
        for name in sorted(EXPECTED.difference(seen)):
            url = ATTACHMENTS + "?" + urlencode({"name":name})
            report["named_attachment_attempts"].append(name)
            with opened(url) as f:
                write_csv(f, dest, fields, seen, name, "ScienceBase named attachment")
    check_census(seen)
    return archive


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test", action="store_true")
    parser.add_argument("--edges", type=pathlib.Path)
    parser.add_argument("--out", type=pathlib.Path)
    args = parser.parse_args()
    if args.self_test:
        suite = unittest.defaultTestLoader.discover(str(ROOT / "tests"), pattern="test_bbl_*.py")
        return 0 if unittest.TextTestRunner().run(suite).wasSuccessful() else 1
    if not args.out or not args.edges:
        parser.error("--edges and --out are required")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    report = dict(version="BBL-independent-movement-source-v3", doi=DOI, expected_group_files=57,
                  verified_group_files={}, catalogued_resource_errors=[], resource_receipts=[],
                  named_attachment_attempts=[], national_census_complete=False,
                  inference="no movement-rate or rail-effect estimate")
    stage = "verify FGDC distribution metadata"
    code = 1
    try:
        fields = save_metadata(args.out.with_name("bbl_2026_published_metadata.xml"), report)
        with tempfile.TemporaryDirectory() as tmp:
            folder = pathlib.Path(tmp)
            stage = "obtain all 57 published event files"
            archive = collect(folder, fields, report)
            report["national_census_complete"] = True
            stage = "verify frozen boundary artifact"
            edge_bytes = args.edges.read_bytes()
            edges = json.loads(edge_bytes)
            if edges["version"] != "railstatus-direct-grid-boundary-v1" or edges["source_verified"] is not True:
                raise ValueError("unverified frozen rail boundary artifact")
            report["boundary_sha256"] = hashlib.sha256(edge_bytes).hexdigest()
            flags = {c:{tuple(sorted((tuple(e["a"]),tuple(e["b"])))) for e in edges["edges"][str(WIDTH)][c]}
                     for c in ("active_normal","inactive_normal")}
            stage = "match traits using frozen AVONET and official BBL species table"
            try:
                avonet = folder / "avonet.csv"
                avonet.write_bytes(small(AV, 10_000_000))
                mapping, traits = load_traits(avonet, None)
                if not mapping:
                    raise ValueError("no BBL species codes matched frozen AVONET")
                report["traits"] = traits
            except (OSError, ValueError, KeyError) as err:
                mapping = {}
                report["trait_error"] = problem(err)
            stage = "audit banding and live recapture endpoints"
            result = audit([archive], flags, mapping, source="usgs-group-files")
            if result["release_year"] != 2026 or result["found_groups"] != list(range(1,58)):
                raise ValueError("analysis scanned a different group census")
            if any(result["by_group"][g].get("rows", 0) == 0 for g in result["found_groups"]):
                raise ValueError("at least one species group has no event records")
            result["partial_release"] = False
            report["event_audit"] = result
            report["status"] = "national endpoint support counted" if mapping else "national endpoint support counted; traits unavailable"
            report["limits"] = ["Record sources include encounters and routine recaptures; code 66 is required.",
                "Encounter species assignments originate with finders. Dates and species codes must agree across records.",
                "Capture-station operation, effort and reporting coverage are not measured by these counts."]
            code = 0
    except Exception as err:
        report.update(status="incomplete", blocked_stage=stage, error=problem(err))
    finally:
        args.out.write_text(json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n")
        print(json.dumps({k:report.get(k) for k in ("status","national_census_complete","blocked_stage","error",
                           "named_attachment_attempts")}), flush=True)
        if "event_audit" in report:
            print(json.dumps(report["event_audit"]["qa"]),flush=True)
    return code


if __name__ == "__main__":
    sys.exit(main())
