"""Retrieve the exact Movebank candidate archives listed by file_inventory.csv.

Usage: python replay_archives.py DIRECTORY [--workers 4] [--verify-only]
Run from any directory. No coordinates are written into this source tree unless
it is explicitly selected as DIRECTORY.
"""
import argparse
import csv
import hashlib
import os
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import requests


def digest(path):
    h = hashlib.md5()
    with path.open("rb") as src:
        for chunk in iter(lambda: src.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def retrieve(row, directory, verify_only):
    path = directory / (row["uuid"] + Path(row["file"]).suffix.lower())
    expected = int(row["expected_bytes"])

    def valid(p):
        return p.exists() and p.stat().st_size == expected and digest(p) == row["md5"]

    if valid(path):
        return
    if verify_only:
        raise ValueError(f"Missing or failed MD5: {path.name}")
    part = path.with_suffix(".part")
    for attempt in range(6):
        try:
            offset = part.stat().st_size if part.exists() else 0
            if offset >= expected:
                if valid(part):
                    os.replace(part, path)
                    return
                part.unlink()
                offset = 0
            headers = {"Range": f"bytes={offset}-", "Accept-Encoding": "identity"}
            with requests.get(row["url"], headers=headers, stream=True, timeout=(25, 65)) as response:
                response.raise_for_status()
                if response.status_code == 206:
                    if not response.headers.get("Content-Range", "").startswith(f"bytes {offset}-"):
                        raise ValueError("Unexpected byte range")
                elif response.status_code == 200:
                    offset = 0
                else:
                    raise ValueError(f"Unexpected HTTP status {response.status_code}")
                with part.open("ab" if offset else "wb") as output:
                    for chunk in response.iter_content(1024 * 1024):
                        output.write(chunk)
            if valid(part):
                os.replace(part, path)
                return
            raise ValueError(f"Invalid size or checksum: {path.name}")
        except (OSError, ValueError, requests.RequestException):
            if attempt == 5:
                raise
            time.sleep(2 ** attempt)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--verify-only", action="store_true")
    args = parser.parse_args()
    args.directory.mkdir(parents=True, exist_ok=True)
    with Path(__file__).with_name("file_inventory.csv").open(encoding="utf-8", newline="") as src:
        rows = [row for row in csv.DictReader(src) if row["acquisition_candidate"] == "True"]
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        for _ in pool.map(lambda row: retrieve(row, args.directory, args.verify_only), rows):
            pass
    print(f"Verified {len(rows)} archive checksums.")
