#!/usr/bin/env python3
"""Metadata-only availability check for the exact original iNaturalist snapshot.

No GET of observations, taxa, images, observer records or archive bodies.
HEAD and public prefix listing only; access failure is not evidence of absence.
"""
import argparse
import datetime as dt
import json
from pathlib import Path

import boto3
from botocore import UNSIGNED
from botocore.config import Config
from botocore.exceptions import ClientError, BotoCoreError

ROOT=Path(__file__).resolve().parents[1]
MANIFEST=ROOT/"docs/railway_edges/HWI_REPRODUCIBILITY_MANIFEST_20261207.json"

def iso(v):
    return v.isoformat() if hasattr(v,"isoformat") else v

def head(s3,bucket,key):
    try:
        x=s3.head_object(Bucket=bucket,Key=key)
        return {"status":"accessible","key":key,
                "etag":x.get("ETag","").strip('"'),
                "bytes":x.get("ContentLength"),
                "last_modified":iso(x.get("LastModified")),
                "version_id":x.get("VersionId")}
    except ClientError as exc:
        e=exc.response
        return {"status":"not_retrieved","key":key,
                "error_code":e.get("Error",{}).get("Code"),
                "http":e.get("ResponseMetadata",{}).get("HTTPStatusCode")}
    except BotoCoreError as exc:
        return {"status":"connection_or_client_error","key":key,
                "error_type":type(exc).__name__}

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    source=json.loads(MANIFEST.read_text())["raw_sources"]["iNaturalist"]
    bucket=source["bucket"]
    s3=boto3.client("s3",region_name="us-east-1",
        config=Config(signature_version=UNSIGNED,connect_timeout=10,
                      read_timeout=20,retries={"max_attempts":1}))
    roots=[]
    for original in source["objects"]:
        h=head(s3,bucket,original["key"])
        h["expected_bytes"]=original["bytes"]
        h["expected_etag"]=original["etag"]
        h["expected_sha256"]=original["sha256"]
        h["metadata_match"]=(h["status"]=="accessible" and
            h["bytes"]==original["bytes"] and h["etag"]==original["etag"])
        roots.append(h)
    # Naming convention is documented by iNaturalist; existence is tested,
    # not assumed. A date on a bundle is not proof of compressed-byte identity.
    target="metadata/inaturalist-open-data-20261027.tar.gz"
    dated=head(s3,bucket,target)
    listing={"status":"not_checked"}
    try:
        objects=[]
        for page in s3.get_paginator("list_objects_v2").paginate(
                Bucket=bucket,Prefix="metadata/inaturalist-open-data-2026"):
            for obj in page.get("Contents",[]):
                objects.append({"key":obj["Key"],"bytes":obj["Size"],
                                "last_modified":iso(obj.get("LastModified"))})
        listing={"status":"accessible","keys":objects}
    except ClientError as exc:
        listing={"status":"not_retrieved",
                 "error_code":exc.response.get("Error",{}).get("Code")}
    except BotoCoreError as exc:
        listing={"status":"connection_or_client_error","error_type":type(exc).__name__}
    if all(x["metadata_match"] for x in roots):
        decision="root_metadata_match_sha256_still_required"
    elif dated["status"]=="accessible":
        decision="dated_bundle_accessible_members_and_sha256_unverified"
    else:
        decision="exact_original_bytes_not_located"
    receipt={"version":"tetsu-hwi-raw-source-preflight-v1",
        "checked_at_utc":dt.datetime.now(dt.timezone.utc).isoformat(),
        "bucket":bucket,"root_objects":roots,"dated_candidate":dated,
        "public_listing":listing,"decision":decision,
        "scope":"Public object metadata only; no byte hash of source bodies, no raw scan, no retrieval of personal data. A 403, 404 or connection error does not establish permanent loss of an old source.",
        "required_next":"Only exact compressed input SHA256 matches can authorize the original scanner. If a dated bundle exists, inspect its member format and hashes in a separate authorized workflow. Do not silently substitute a newer monthly snapshot."}
    a.out.parent.mkdir(parents=True,exist_ok=True)
    a.out.write_text(json.dumps(receipt,indent=2)+"\n")
    print("RAW_SOURCE_PREFLIGHT "+json.dumps(receipt,allow_nan=False),flush=True)

if __name__=="__main__":
    main()
