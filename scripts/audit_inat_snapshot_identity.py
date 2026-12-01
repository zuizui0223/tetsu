#!/usr/bin/env python3
"""Audit public iNaturalist archive identity only; no occurrence data read."""
import argparse,json
from pathlib import Path
import boto3
from botocore import UNSIGNED
from botocore.config import Config
from botocore.exceptions import ClientError

BUCKET="inaturalist-open-data"
OLD={"taxa.csv.gz":("0a6a162c57bb2f24ea4f00c76c20080d",40184871),
     "observations.csv.gz":("4539360677c8190d9aa12dbf6982ee72-27",13697505636)}
def receipt(r):
    return {"etag":r["ETag"].strip('"'),"bytes":int(r["ContentLength"]),
            "last_modified":r["LastModified"].isoformat(),"version_id":r.get("VersionId"),
            "metadata":r.get("Metadata",{})}
def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    c=boto3.client("s3",region_name="us-east-1",config=Config(signature_version=UNSIGNED,connect_timeout=20,read_timeout=60,retries={"max_attempts":2}))
    out={}
    for key,(etag,size) in OLD.items():
        now=receipt(c.head_object(Bucket=BUCKET,Key=key))
        item={"current":now,"original":{"etag":etag,"bytes":size},"original_available":now["etag"]==etag and now["bytes"]==size}
        if not item["original_available"]:
            try:
                result=c.list_object_versions(Bucket=BUCKET,Prefix=key,MaxKeys=1000)
                if result.get("IsTruncated"):item["version_listing_status"]="truncated_not_exhaustive"
                else:item["version_listing_status"]="complete"
                matches=[r for r in result.get("Versions",[]) if r["Key"]==key and r["ETag"].strip('"')==etag and int(r["Size"])==size]
                item["matching_versions"]=len(matches)
                if len(matches)==1:
                    try:
                        r=receipt(c.head_object(Bucket=BUCKET,Key=key,VersionId=matches[0]["VersionId"]))
                        if r["etag"]==etag and r["bytes"]==size:item["original_available"]=True;item["original_version"]=r
                    except ClientError as e:item["historical_head_status"]=e.response["Error"]["Code"]
            except ClientError as e:item["version_listing_status"]=e.response["Error"]["Code"]
        out[key]=item
    ans={"version":"inat-public-snapshot-identity-v1","bucket":BUCKET,"objects":out,"original_pair_available":all(x["original_available"] for x in out.values()),
         "limits":["Metadata only; no original bytes or ecological observations inspected","Current ETag and size are identity receipts, not SHA256 of downloaded bytes","Historical version availability is limited to the accessible public interface"]}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(ans,indent=2))
    print(json.dumps(ans),flush=True)
if __name__=="__main__":main()
