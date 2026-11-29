#!/usr/bin/env python3
"""Restore two TSVs from the publisher's dated October archive without saving the tar."""
import argparse
import hashlib
import io
import json
import os
import shutil
import subprocess
import tarfile
import zlib
from pathlib import Path

from scan_bird_open369 import OBS_SHA256, TAXA_SHA256

BUCKET = "inaturalist-open-data"
RELEASE = "inaturalist-open-data-20261027"
KEY = f"metadata/{RELEASE}.tar.gz"
ETAG = "c7001b0a7766bd93f9128f542edb0243-71"
SIZE = 36704646167
EXPECTED = {"observations.csv": (13697505636, OBS_SHA256), "taxa.csv": (40184871, TAXA_SHA256)}
ROWS = {"observations.csv": 288721938, "taxa.csv": 1675070}
CHUNK = 1 << 20
NODE_PIPE = "const z=require('node:zlib');require('node:stream').pipeline(process.stdin,z.createGzip(),process.stdout,e=>{if(e){console.error(e);process.exitCode=1}})"


class RangeReader:
    """Resume interrupted S3 transfers at the last byte returned to tarfile."""
    def __init__(self, client):
        self.client, self.position, self.body = client, 0, None
        self.end = -1

    def read(self, size):
        if self.position >= SIZE or not size:
            return b""
        for attempt in range(4):
            try:
                if self.body is None:
                    self.end = min(SIZE, self.position + 128 * CHUNK) - 1
                    response = self.client.get_object(
                        Bucket=BUCKET, Key=KEY, IfMatch=f'"{ETAG}"',
                        Range=f"bytes={self.position}-{self.end}",
                    )
                    self.body = response["Body"]
                    if (response["ETag"].strip('"') != ETAG
                            or response["ContentRange"] != f"bytes {self.position}-{self.end}/{SIZE}"):
                        raise ValueError("October archive range identity changed")
                block = self.body.read(min(size, self.end - self.position + 1))
                if not block:
                    raise OSError("Unexpected short archive range")
                self.position += len(block)
                if self.position > self.end:
                    self.close()
                return block
            except ValueError:
                self.close()
                raise
            except Exception:
                self.close()
                if attempt == 3:
                    raise

    def close(self):
        if self.body is not None:
            self.body.close()
            self.body = None


def matches_prefix(compressed, node):
    raw = zlib.decompressobj(31).decompress(compressed)
    if node is None:
        candidate = zlib.compress(raw, level=6, wbits=31)
    else:
        candidate = subprocess.run([node, "-e", NODE_PIPE], input=raw,
                                   capture_output=True, check=True).stdout
    # Exclude the last pending deflate blocks: the comparison stream is shorter.
    length = min(len(compressed), len(candidate)) - 32768
    return length > 0 and candidate[:length] == compressed[:length]


def select_encoder(client):
    # Use only the current compressed taxonomy prefix to identify the publisher's
    # zlib implementation. No biological inputs are taken from this object.
    candidates = list(dict.fromkeys(x for x in [shutil.which("node")] if x))
    cache = os.getenv("RUNNER_TOOL_CACHE")
    if cache:
        candidates.extend(str(p) for p in sorted(Path(cache).glob("node/*/x64/bin/node"), reverse=True))
    body = client.get_object(Bucket=BUCKET, Key="taxa.csv.gz", Range="bytes=0-1048575")["Body"]
    try:
        prefix = body.read()
    finally:
        body.close()
    for node in [*dict.fromkeys(candidates), None]:
        if matches_prefix(prefix, node):
            return node
    return candidates[0] if candidates else None


def gzip_member(member, dest, node, parallel=False):
    digest = hashlib.sha256()
    length = lines = 0
    tail = b""
    with dest.open("wb") as output:
        # The dated tar member is authoritative. Parallel gzip keeps the 33 GB
        # observation table on disk only as a compact, lossless local copy.
        pigz = shutil.which("pigz") if parallel else None
        command = ([pigz, "-1", "-p", "3", "-c"] if pigz else
                   [node, "-e", NODE_PIPE] if node else None)
        proc = subprocess.Popen(command, stdin=subprocess.PIPE, stdout=output) if command else None
        compressor = None if proc else zlib.compressobj(level=6, wbits=31)
        try:
            while block := member.read(4 * CHUNK):
                length += len(block)
                lines += block.count(b"\n")
                tail = block[-1:]
                digest.update(block)
                if proc:
                    proc.stdin.write(block)
                else:
                    output.write(compressor.compress(block))
            if proc:
                proc.stdin.close()
                if proc.wait():
                    raise RuntimeError("Node zlib compression failed")
            else:
                output.write(compressor.flush())
        finally:
            if proc and proc.poll() is None:
                proc.kill()
                proc.wait()
    with dest.open("rb") as source:
        compressed_digest = hashlib.file_digest(source, "sha256").hexdigest()
    return {"raw_bytes": length, "raw_sha256": digest.hexdigest(), "rows": lines + int(bool(tail) and tail != b"\n") - 1,
            "gzip_bytes": dest.stat().st_size, "gzip_sha256": compressed_digest}


def extract(source, dest, expected, node, authenticated_archive=False):
    receipt = {}
    for_name = {f"{RELEASE}/{name}": name for name in expected}
    # tarfile's r|gz performs the outer decompression incrementally.
    with tarfile.open(fileobj=source, mode="r|gz", bufsize=CHUNK) as tar:
        for info in tar:
            name = for_name.get(info.name.removeprefix("./"))
            if name is None:
                continue
            if not info.isfile() or name in receipt:
                raise ValueError("Unexpected archive member type or duplicate")
            print(f"Restoring {name} ({info.size} bytes)", flush=True)
            temp = dest / f"{name}.part"
            try:
                with tar.extractfile(info) as member:
                    dates = gzip_member(member, temp, node, parallel=authenticated_archive and name == "observations.csv")
                if dates["raw_bytes"] != info.size:
                    raise ValueError(f"Truncated archive member: {name}")
                dates["root_gzip_identical"] = (dates["gzip_bytes"], dates["gzip_sha256"]) == expected[name]
                if authenticated_archive:
                    if dates["rows"] != ROWS[name] or (name == "observations.csv" and info.size != 33573892556):
                        raise ValueError(f"Archived census disagrees with October source: {name}")
                elif not dates["root_gzip_identical"]:
                    raise ValueError(f"Unauthenticated archive and different checksum: {name}")
                temp.replace(dest / f"{name}.gz")
                receipt[name] = dates
                print(json.dumps({"restored_member": name, **dates}), flush=True)
            finally:
                temp.unlink(missing_ok=True)
            if len(receipt) == len(expected):
                break
    if set(receipt) != set(expected):
        raise ValueError("Required October source members missing")
    return receipt


def main():
    from scan_fullworld_2025_iNat_plant_macro_grid_v369 import source_client
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out-dir", type=Path, required=True)
    args = parser.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    receipt_path = args.out_dir / "october_release.json"
    receipt_path.unlink(missing_ok=True)
    client = source_client()
    head = client.head_object(Bucket=BUCKET, Key=KEY)
    if head["ETag"].strip('"') != ETAG or head["ContentLength"] != SIZE:
        raise ValueError("Publisher's dated October archive changed")
    node = select_encoder(client)
    print(json.dumps({"release": KEY, "etag": ETAG, "encoder": node or "python-zlib"}), flush=True)
    source = RangeReader(client)
    try:
        receipt = extract(source, args.out_dir, EXPECTED, node, authenticated_archive=True)
    finally:
        source.close()
    receipt_path.write_text(json.dumps({"archive_key": KEY, "archive_etag": ETAG, "archive_bytes": SIZE,
                                        "members": receipt}), encoding="utf-8")


if __name__ == "__main__":
    main()
