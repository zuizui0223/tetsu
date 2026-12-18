#!/usr/bin/env python3
"""Reconstruct archived HWI pair aggregates from the authenticated dated TAR.

Plain CSV member identity and exact aggregate equality are separate from the
unavailable original compressed-root byte hashes. Never mislabel either.
No raw row, taxon list, observer ID or precise location is uploaded.
"""
import argparse
from collections import Counter,defaultdict
from contextlib import ExitStack
import csv
import gc
import gzip
import hashlib
import io
import json
import math
import os
from pathlib import Path,PurePosixPath
import subprocess
import sys
import tarfile

import boto3
from botocore import UNSIGNED
from botocore.config import Config
from pyproj import Transformer
from replay_archived_hwi_historical import verified_inputs,require

ROOT=Path(__file__).resolve().parents[1]
DOCS=ROOT/"docs/railway_edges"
MANIFEST=DOCS/"HWI_RAW_AGGREGATE_RECONSTRUCTION_MANIFEST_20261208.json"

def read(path):
    return json.loads(path.read_text())

def normalized(x):
    return json.loads(json.dumps(x,allow_nan=False))

def digest_json(x):
    return hashlib.sha256(json.dumps(x,sort_keys=True,separators=(",",":"),
        allow_nan=False).encode()).hexdigest()

class HashRaw(io.RawIOBase):
    def __init__(self,f):
        self.f=f
        self.bytes=0
        self.hash=hashlib.sha256()
    def readable(self):return True
    def readinto(self,b):
        data=self.f.read(len(b))
        n=len(data)
        if n:b[:n]=data;self.bytes+=n;self.hash.update(data)
        return n
    def close(self):
        if not self.closed:
            self.f.close()
        super().close()

class CountingSource:
    def __init__(self,body):
        self.body=body;self.bytes=0
    def read(self,n=-1):
        b=self.body.read(n);self.bytes+=len(b);return b

def record(a,report):
    a.out.parent.mkdir(parents=True,exist_ok=True)
    a.out.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")

def spool_observations(member,item,work,common_cells,h):
    raw=HashRaw(member)
    qa=Counter()
    transformer=Transformer.from_crs(4326,6933,always_xy=True)
    paths={y:work/(y+".tsv.gz") for y in ("2018_2022","2023","2024","2025")}
    with ExitStack() as stack:
        txt=stack.enter_context(io.TextIOWrapper(io.BufferedReader(raw,buffer_size=1024*1024),
                                               encoding="utf-8",newline="",errors="strict"))
        writers={y:csv.writer(stack.enter_context(gzip.open(p,"wt",compresslevel=1,
                      encoding="utf-8",newline="")),delimiter="\t",lineterminator="\n")
                 for y,p in paths.items()}
        rows=csv.DictReader(txt,delimiter="\t",quoting=csv.QUOTE_NONE)
        require({"observed_on","quality_grade","taxon_id","positional_accuracy",
                 "longitude","latitude","observer_id"}<=set(rows.fieldnames or []),
                "Observation schema mismatch")
        for row in rows:
            qa["rows"]+=1
            if qa["rows"]%10_000_000==0:
                print("RAW_ROWS_PROCESSED",qa["rows"],flush=True)
            date=row["observed_on"]
            year=date[:4]
            if year in ("2023","2024","2025") and date.startswith(year+"-"):
                period=year
            elif h.period(date)=="2018_2022":
                period="2018_2022"
            else:continue
            if row["quality_grade"].strip().lower().replace(" ","_").replace("-","_")!="research":
                continue
            try:
                tid=int(row["taxon_id"]);u=float(row["positional_accuracy"])
                lon=float(row["longitude"]);lat=float(row["latitude"])
            except (TypeError,ValueError):continue
            if not math.isfinite(u) or not 0<=u<=h.MAX_UNCERT_M:continue
            k=h.source_coarse_cell(lon,lat,transformer,h.W)
            if k not in common_cells:continue
            # Store only coarse cells, taxon/observer IDs in private temporary
            # files until taxonomy is encountered. Never store coordinates,
            # source observation IDs or user names.
            obs=row["observer_id"] or ""
            strict=int(period!="2025" or h.period(date)=="2025")
            writers[period].writerow((k[0],k[1],tid,obs,strict))
            qa["spooled_"+period]+=1
    require(raw.bytes==item.size,"Observation member length mismatch")
    return paths,{"bytes":raw.bytes,"plain_sha256":raw.hash.hexdigest(),
                  "rows":qa["rows"],"spooled_counts":dict(qa)}

def extract_targets(a,m,common_cells,h,report):
    s=m["source_bundle"]
    client=boto3.client("s3",region_name="us-east-1",
       config=Config(signature_version=UNSIGNED,connect_timeout=30,
                     read_timeout=120,retries={"max_attempts":2}))
    meta=client.head_object(Bucket=s["bucket"],Key=s["key"])
    require(meta["ContentLength"]==s["bytes"] and meta["ETag"].strip('"')==s["etag"],
            "Dated archive metadata changed")
    response=client.get_object(Bucket=s["bucket"],Key=s["key"],
                              IfMatch='"'+s["etag"]+'"')
    require(response["ContentLength"]==s["bytes"] and
            response["ETag"].strip('"')==s["etag"],"Wrong archive response")
    seen=set();spools=None;taxa_path=a.work/"taxa_plain.csv"
    with response["Body"] as body:
        stream=CountingSource(body)
        with tarfile.open(fileobj=stream,mode="r|gz",bufsize=1024*1024) as tar:
            for item in tar:
                if not item.isfile():continue
                name=PurePosixPath(item.name).name
                if name not in (s["observations_member"],s["taxonomy_member"]):continue
                require(name not in seen,"Duplicate target TAR member")
                seen.add(name)
                member=tar.extractfile(item)
                require(member is not None,"Missing regular member")
                if name==s["observations_member"]:
                    require(item.size==s["observations_plain_bytes"],"Observation member header changed")
                    spools,r=spool_observations(member,item,a.work,common_cells,h)
                    require(r["rows"]==s["expected_observation_rows"],"Original row count not reproduced")
                    report["observations_plain"]=r
                else:
                    require(0<item.size<1_000_000_000,"Unexpected taxonomy member size")
                    hashobj=hashlib.sha256();n=0
                    with member, taxa_path.open("wb") as f:
                        while True:
                            b=member.read(1024*1024)
                            if not b:break
                            f.write(b);hashobj.update(b);n+=len(b)
                    require(n==item.size,"Taxonomy member length mismatch")
                    report["taxonomy_plain"]={"bytes":n,"plain_sha256":hashobj.hexdigest()}
                report["archive_prefix_bytes_read"]=stream.bytes
                report["status"]="member_extracted"
                record(a,report)
                if len(seen)==2:break
    require(seen=={s["observations_member"],s["taxonomy_member"]} and spools is not None,
            "Both required plain members not found")
    return spools,taxa_path

def build_traits(a,m,taxa_path,h,report):
    # Reuse original taxonomy and matching algorithms. Adapt ONLY the
    # authenticated plain-source reader/length, not the old compressed hashes.
    # names() verifies the true plain-member hash on its second pass.
    import scan_world_railstatus_cross_taxa as cross
    import scan_world_railstatus_bird_avonet_guilds as av
    import scan_world_railstatus_bird_conditional_hwi as ch
    n=report["taxonomy_plain"]["bytes"]
    plain_sha=report["taxonomy_plain"]["plain_sha256"]
    def open_plain(client,key,etag,expected_bytes):
        require(key=="taxa.csv.gz" and expected_bytes==n,
                "Plain adapter invoked for unexpected source")
        raw=HashRaw(taxa_path.open("rb"))
        txt=io.TextIOWrapper(io.BufferedReader(raw,buffer_size=1024*1024),
                             encoding="utf-8",newline="",errors="strict")
        return csv.DictReader(txt,delimiter="\t",quoting=csv.QUOTE_NONE),raw,txt
    cross.open_original_source=open_plain;cross.TAXA_BYTES=n
    av.open_original_source=open_plain;av.TAXA_BYTES=n
    canonical,counts,sha=cross.taxonomy(None)
    require(sha==plain_sha,"Plain taxonomy SHA mismatch")
    names=av.names(None,canonical,plain_sha)
    trait_path=a.work/"avonet.csv"
    trait=m["trait"]
    raw=trait_path.read_bytes()
    require(len(raw)==trait["bytes"] and hashlib.sha256(raw).hexdigest()==trait["sha256"],
            "Wrong original trait source")
    require(hashlib.sha1(f"blob {len(raw)}\0".encode()+raw).hexdigest()==trait["git_blob_sha1"],
            "Wrong original trait Git blob")
    traits=av.validate(av.csv_rows(raw))
    og,oq=av.match(traits,names)
    cg,cq=ch.conditioned_match(traits,names)
    report["trait_source_sha256"]=trait["sha256"]
    report["trait_match"]=oq
    report["joint_species_counts"]=cq["joint_species_counts"]
    report["canonical_species_counts"]=counts
    return canonical,og,cg,oq,cq,av,ch

def rebuild_period(path,period,canonical,original,conditional,h,av,ch):
    full=defaultdict(h.bucket)
    gids=tuple(sorted(set(av.GUILDS)|set(ch.GUILDS)))
    guild={g:defaultdict(h.bucket) for g in gids}
    n=0;bad2025=0
    with gzip.open(path,"rt",encoding="utf-8",newline="") as f:
        for row in csv.reader(f,delimiter="\t"):
            ix,iy,tid,obs,strict=row
            hit=canonical.get(int(tid))
            if hit is None or hit[0]!="birds":continue
            k=(int(ix),int(iy));t=hit[1]
            try:o=int(obs) if obs else None
            except ValueError:raise ValueError("Invalid observer ID field") from None
            n+=1
            if period=="2025" and strict!="1":bad2025+=1
            h.add(full[k],t,o)
            gs=set(conditional.get(t,()))
            if period!="2018_2022":gs.update(original.get(t,()))
            for g in sorted(gs):h.add(guild[g][k],t,o)
    require(bad2025==0,"2025 annual and historical date gates differ; no silent adaptation")
    return full,guild,n

def check_guilds(guild,keys,expected,gids,av,label):
    entries=0
    for k in sorted(keys):
        a,b=k
        values={}
        for g in gids:
            A=guild[g].get(a);B=guild[g].get(b)
            v=av.group_pair(A,B) if A is not None and B is not None else None
            if v is not None:values[g]=normalized(v)
        # No identifiers are included in errors or receipts.
        require(values==expected[k]["guilds"],label+": guild aggregate mismatch")
        entries+=len(values)
    return entries

def main():
    p=argparse.ArgumentParser()
    for k in ("archives","work","helpers","out"):
        p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--fetch",action="store_true")
    a=p.parse_args()
    os.umask(0o077)
    m=read(MANIFEST)
    require(m["version"]=="tetsu-hwi-dated-archive-aggregate-reconstruction-v1","Bad manifest")
    ref=subprocess.check_output(["git","-C",str(a.helpers),"rev-parse","HEAD"],text=True).strip()
    require(ref==m["original_estimator"],"Wrong original helper checkout")
    files,inputs=verified_inputs(m,a.archives,a.work,a.fetch)
    hist,cond,annual,split,guild=(read(files[k]) for k in
                                   ("historical","conditional","annual","split","guild"))
    require(hist["version"]=="railstatus-avonet-heldback-2018-22-hwi-pairs-v1"
            and cond["version"]=="railstatus-avonet-conditional-hwi-pairs-v1"
            and guild["version"]=="railstatus-avonet-bird-guild-observer-beta-v1"
            and annual["version"]=="railstatus-fixed-2025-observer-split-annual-v1"
            and split["version"]=="railstatus-four-taxon-observer-split-beta-v1",
            "Wrong archived aggregate versions")
    for k in ("obs_sha256","taxa_sha256","split_seed"):
        require(len({v[k] for v in (hist,cond,annual,split,guild)})==1,
                "Archived source identity mismatch")
    sys.path.insert(0,str(a.helpers.resolve()/"scripts"))
    import scan_world_railstatus_bird_historical_hwi as h
    require(hist["split_seed"]==h.SALT.decode(),"Wrong observer split")
    pk=h.pair_key
    oldfull={y:{pk(x):x for x in annual["pairs"][y]["birds"]} for y in ("2023","2024")}
    oldfull["2025"]={pk(x):x for x in split["pairs"][str(h.W)]["birds"] if "split_similarity" in x}
    common=set.intersection(*(set(v) for v in oldfull.values()))
    require(len(common)==1645,"Original fixed candidate geography changed")
    oldcond={y:{pk(x):x for x in cond["pairs"][y]} for y in ("2023","2024","2025")}
    oldguild={y:{pk(x):x for x in guild["pairs"][y]} for y in ("2023","2024","2025")}
    oldhist={y:{pk(x):x for x in hist["pairs"][y]} for y in h.PERIODS}
    require(all(set(v)==common for v in oldcond.values()) and
            all(set(v)==common for v in oldguild.values()) and
            set(oldhist["2025"])==common and set(oldhist["2018_2022"])<=common,
            "Original aggregate support changed")
    report={"version":"tetsu-hwi-dated-archive-aggregate-reconstruction-receipt-v1",
            "status":"started","original_estimator":ref,"input_archives":inputs,
            "source_bundle":m["source_bundle"],"scope":m["scope"],
            "compressed_root_hash_equivalence":"not established",
            "periods":{}}
    record(a,report)
    spools,taxa=extract_targets(a,m,{k for pair in common for k in pair},h,report)
    canonical,og,cg,oq,cq,av,ch=build_traits(a,m,taxa,h,report)
    require(oq==guild["source"]["match"] and cq==cond["source"]["match"] and
            cq==hist["source"]["match"],"Original trait matching diagnostics differ")
    report["status"]="trait_match_pass";record(a,report)
    for period in ("2023","2024","2025","2018_2022"):
        full,gg,n=rebuild_period(spools[period],period,canonical,og,cg,h,av,ch)
        got={pk(x):normalized(x) for x in h.pair_rows(full) if pk(x) in common}
        if period=="2018_2022":
            got={k:v for k,v in got.items() if "split_similarity" in v}
            keys=set(oldhist[period])
            require(set(got)==keys and all(got[k]==oldhist[period][k]["full"] for k in keys),
                    "Historical full aggregate mismatch")
            require(n==hist["source_qa"][period+"_bird_records"],"Historical record count mismatch")
            hcount=check_guilds(gg,keys,oldhist[period],ch.GUILDS,av,"historical")
            detail={"full_pairs":len(keys),"historical_guild_entries":hcount}
        else:
            keys=common
            require(set(got)==keys and all(got[k]==oldfull[period][k] for k in keys),
                    "Annual full aggregate mismatch")
            require(n==cond["source_qa"][period+"_bird_records"],"Annual record count mismatch")
            original_count=check_guilds(gg,keys,oldguild[period],av.GUILDS,av,"original")
            conditional_count=check_guilds(gg,keys,oldcond[period],ch.GUILDS,av,"conditional")
            detail={"full_pairs":len(keys),"original_guild_entries":original_count,
                    "conditional_guild_entries":conditional_count}
            if period=="2025":
                require(n==hist["source_qa"]["2025_bird_records"] and
                        all(got[k]==oldhist[period][k]["full"] for k in keys),
                        "Historical 2025 benchmark differs")
                detail["historical_guild_entries"]=check_guilds(
                    gg,keys,oldhist[period],ch.GUILDS,av,"historical 2025")
        report["periods"][period]={"status":"exact_aggregate_match","bird_records":n,
                                    **detail}
        record(a,report)
        print("RAW_PERIOD_MATCH "+json.dumps({period:report["periods"][period]}),flush=True)
        del full,gg,got
        spools[period].unlink()
        gc.collect()
    report["status"]="pass_exact_scientific_aggregate_reconstruction"
    record(a,report)
    print("RAW_AGGREGATE_RECONSTRUCTION "+json.dumps(report,allow_nan=False),flush=True)

if __name__=="__main__":
    main()
