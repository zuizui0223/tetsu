"""Frozen global observer-disjoint non-adjacent bird pair replay.

The original monthly root files were superseded. Read the archived tar stream
conditionally by ETag; never extract raw observation data onto the runner.
Require exact original compressed member SHA/size and all original guild rows.
No species, observer IDs, or precise coordinates exported.
"""
import argparse,csv,gzip,hashlib,io,json,tarfile
from pathlib import Path
from collections import defaultdict
from itertools import combinations
import numpy as np
from scan_fullworld_2025_iNat_plant_macro_grid_v369 import S3,source_client,HashReader,OBS_ETAG,OBS_BYTES,TAXA_ETAG,TAXA_BYTES
import scan_world_railstatus_cross_taxa as cross
import scan_world_railstatus_bird_avonet_guilds as guild
from scan_world_railstatus_observer_split_beta import split_counts,eligible,SALT
from analyze_hwi_centre_state_annual_bridge import load,FRAME_SHA,key,YEARS
from analyze_hwi_rail_axial_orientation import direction

ARCHIVE="metadata/inaturalist-open-data-20261027.tar.gz"
ETAG="c7001b0a7766bd93f9128f542edb0243-71"
SIZE=36704646167
GUILD_SHA="27c3547c272415fd1c2837225fbab6f38c501c694dc7ff3ee8eec427821133e2"
GUILDS=("low_HWI","high_HWI")
def archived_member(client,name,size):
    h=client.head_object(Bucket=S3,Key=ARCHIVE)
    assert h["ETag"].strip('"')==ETAG and h["ContentLength"]==SIZE,"October archive identity changed"
    r=client.get_object(Bucket=S3,Key=ARCHIVE,IfMatch='"'+ETAG+'"')
    assert r["ContentLength"]==SIZE and r["ETag"].strip('"')==ETAG
    body=r["Body"]
    t=tarfile.open(fileobj=body,mode="r|gz",bufsize=1024*1024)
    try:
        for member in t:
            print("ARCHIVE_MEMBER "+json.dumps({"basename":Path(member.name).name,"bytes":member.size}),flush=True)
            if Path(member.name).name==name and member.isfile():
                if member.size!=size:raise ValueError("Archived member differs from exact original compressed length")
                return t,body,t.extractfile(member)
        raise ValueError("Original compressed member unavailable in archive")
    except BaseException:
        t.close();body.close();raise
class ClosedText(io.TextIOWrapper):
    def close(self):
        try:super().close()
        finally:
            for f in getattr(self,"source_handles",()):f.close()
def normalize(obj):return json.loads(json.dumps(obj))
def run(frame,prior,out,cache):
    f=load(frame,FRAME_SHA,"frozen_hwi_537_frame.json")
    old=load(prior,GUILD_SHA,"bird_avonet_guilds.json")
    assert old["split_seed"]==SALT.decode() and old["guild_half_gate"]==[10,3,5]
    assert old["source"]["match"]["HWI_median_matched_external_pool"]==21
    client=source_client()
    cache.mkdir(parents=True,exist_ok=True)
    tax=cache/"taxa.csv.gz"
    if not tax.exists():
        t,b,s=archived_member(client,"taxa.csv.gz",TAXA_BYTES)
        try:tax.write_bytes(s.read())
        finally:s.close();t.close();b.close()
    assert tax.stat().st_size==TAXA_BYTES and hashlib.sha256(tax.read_bytes()).hexdigest()==old["taxa_sha256"]
    def opener(client,name,etag,size):
        if name=="taxa.csv.gz":
            raw=HashReader(tax.open("rb"));handles=(raw,)
        else:
            assert name=="observations.csv.gz"
            t,b,s=archived_member(client,name,size)
            raw=HashReader(s);handles=(raw,t,b)
        st=ClosedText(gzip.GzipFile(fileobj=raw),encoding="utf-8",newline="",errors="strict")
        st.source_handles=handles
        return csv.DictReader(st,delimiter="\t",quoting=csv.QUOTE_NONE),raw,st
    cross.open_original_source=opener;guild.open_original_source=opener
    tr,receipt=guild.retrieve()
    assert receipt["source_SHA256"]==old["source"]["source"]["source_SHA256"],"Trait source changed"
    canonical,_,sha=cross.taxonomy(client)
    assert sha==old["taxa_sha256"]
    traits,audit=guild.match(tr,guild.names(client,canonical,sha))
    assert audit==old["source"]["match"]
    rows=f["years"]["2025"]
    groups=defaultdict(set);owner={}
    for r in rows:
        b=(r["continent"],*r["block"])
        for c in key(r):
            assert owner.setdefault(c,b)==b
            groups[b].add(c)
    cells=set(owner);assert len(cells)==498 and len(groups)==72
    full,g,qa,osha=guild.scan(client,canonical,traits,cells)
    assert osha==old["obs_sha256"]
    result={}
    for y in YEARS:
        oldrows={key(r):r for r in old["pairs"][y]}
        ref={key(r):r for r in f["years"][y]}
        assert len(ref)==537
        rr=[]
        for block,cs in sorted(groups.items()):
            for a,b in combinations(sorted(cs),2):
                z=direction(a,b)
                if z["km"]>600:continue
                vals={}
                for k in GUILDS:
                    A=g[y][k].get(a);B=g[y][k].get(b)
                    if A is None or B is None:break
                    m=guild.group_pair(A,B)
                    if m is None:break
                    vals[k]=m
                if len(vals)!=2:continue
                p=(a,b)
                v=[float(np.mean([vals[k]["split_similarity"][h]["jaccard"] for h in ("01","10")])) for k in GUILDS]
                if p in ref:
                    for k in GUILDS:assert normalize(vals[k])==oldrows[p]["guilds"][k],("original guild replay",y,p,k)
                    assert abs(v[0]-v[1]+ref[p]["difference_jaccard"])<1e-12
                rr.append(dict(a=a,b=b,block=block,year=int(y),low=v[0],high=v[1],difference=v[0]-v[1],**z))
        assert sum((tuple(r["a"]),tuple(r["b"])) in ref for r in rr)==537
        result[y]=rr
    common=set.intersection(*({key(r) for r in rr} for rr in result.values()))
    for y in YEARS:result[y]=[r for r in result[y] if key(r) in common]
    ans={"version":"global-hwi-multilag-replay-v1","original_source_sha256":osha,"taxa_sha256":sha,"archive_etag":ETAG,
         "original_boundaries_replayed":537,"original_guild_year_entries_replayed":537*3*2,
         "cells":498,"blocks":72,"pairs":len(common),"qa":qa,
         "method":"Exact October archive compressed members and original AVONET/observer halves, original 498 cells, all within-block pairs <=600km with common three-year guild support. No raw taxon or observation data exported.",
         "years":result}
    out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(ans,allow_nan=False))
    print("GLOBAL_MULTILAG_REPLAY "+json.dumps({k:v for k,v in ans.items() if k!="years"},allow_nan=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("frame","prior","out","cache"):p.add_argument("--"+k,type=Path,required=True)
    run(**vars(p.parse_args()))
