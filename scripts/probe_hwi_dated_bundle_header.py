#!/usr/bin/env python3
"""Bounded inspection of the dated iNaturalist TAR header, no row disclosure."""
import argparse
import gzip
import io
import json
from pathlib import Path, PurePosixPath
import tarfile
import zlib
import boto3
from botocore import UNSIGNED
from botocore.config import Config

ROOT=Path(__file__).resolve().parents[1]
RECEIPT=ROOT/"docs/railway_edges/HWI_RAW_SNAPSHOT_PREFLIGHT_20261208.json"
LIMIT=1024*1024
INFLATE_LIMIT=256*1024

def require(ok,msg):
    if not ok: raise ValueError(msg)

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    source=json.loads(RECEIPT.read_text())
    target=source["dated_candidate"]
    s3=boto3.client("s3",region_name="us-east-1",
        config=Config(signature_version=UNSIGNED,connect_timeout=10,
                      read_timeout=20,retries={"max_attempts":1}))
    x=s3.get_object(Bucket=source["bucket"],Key=target["key"],
                    IfMatch='"'+target["etag"]+'"',
                    Range=f"bytes=0-{LIMIT-1}")
    with x["Body"] as body:
        require(x["ResponseMetadata"]["HTTPStatusCode"]==206,"No range response")
        require(x.get("ContentRange")==f"bytes 0-{LIMIT-1}/{target['bytes']}",
                "Wrong range or archive length")
        require(x.get("ETag","").strip('"')==target["etag"],"Archive changed")
        raw=body.read(LIMIT+1)
    require(len(raw)==LIMIT,"Wrong bounded byte count")
    expanded=zlib.decompressobj(wbits=31).decompress(raw,INFLATE_LIMIT)
    headers=[]
    # TarFile parses header metadata; never extractfile(), never print body.
    # The in-memory prefix may end in the first large member.
    try:
        with tarfile.open(fileobj=io.BytesIO(expanded),mode="r:") as tar:
            for item in tar:
                name=PurePosixPath(item.name).name
                # Avoid exposing any unexpected personal filename.
                safe=name if name in ("observations.csv","observations.csv.gz",
                    "taxa.csv","taxa.csv.gz","observers.csv","observers.csv.gz",
                    "photos.csv","photos.csv.gz","projects.csv","projects.csv.gz",
                    "observations_projects.csv","observations_projects.csv.gz") else "[other]"
                headers.append({"member_basename":safe,"size":item.size,
                                "type":"file" if item.isfile() else "non-file"})
                if item.isfile():
                    break
    except (tarfile.TarError,EOFError):
        pass
    first=next((h for h in headers if h["type"]=="file"),None)
    if first is None:
        status="no_regular_member_header_in_bounded_prefix"
    elif first["member_basename"].endswith(".csv.gz"):
        status="first_regular_member_is_gzipped_csv"
    elif first["member_basename"].endswith(".csv"):
        status="first_regular_member_is_plain_csv"
    else:
        status="first_regular_member_format_other"
    report={"version":"tetsu-hwi-dated-bundle-header-v1",
            "archive_key":target["key"],"archive_etag":target["etag"],
            "archive_bytes":target["bytes"],"range_bytes":len(raw),
            "inflated_prefix_bytes":len(expanded),"headers":headers,
            "status":status,"scope":"Only leading member metadata, not all archive members or source hash equivalence; no file-body output or persistence."}
    a.out.parent.mkdir(parents=True,exist_ok=True)
    a.out.write_text(json.dumps(report,indent=2)+"\n")
    print("RAW_BUNDLE_HEADER "+json.dumps(report),flush=True)

if __name__=="__main__":
    main()
