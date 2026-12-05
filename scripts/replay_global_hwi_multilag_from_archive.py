"""Frozen global observer-disjoint non-adjacent bird pair replay.

The original monthly root files were superseded. Read the archived tar stream
conditionally by ETag; never extract raw observation data onto the runner.
Verify the archived plain TSV member lengths and SHA256 receipts, then exact
replay of the original guild rows. Plain member hashes cannot be equated to
compressed root-file hashes; preserve that distinction.
No species, observer IDs, or precise coordinates exported.
"""
import argparse,csv,hashlib,io,json,tarfile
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
PLAIN_SIZES={"taxa.csv":192205683,"observations.csv":33573892556}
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
                if member.size!=size:raise ValueError("Archived member differs from observed plain member length")
                return t,body,t.extractfile(member)
        raise ValueError("Expected plain CSV member unavailable in archive")
    except BaseException:
        t.close();body.close();raise
class CountedRaw(io.RawIOBase):
    """Count and hash exact *uncompressed* archived member bytes."""
    def __init__(self,body):
        super().__init__()
        self.body=body;self.hash=hashlib.sha256();self.bytes=0
    def readable(self):return True
    def readinto(self,buf):
        if self.closed:raise ValueError("read of closed member")
        b=self.body.read(len(buf))
        n=len(b);buf[:n]=b;self.hash.update(b);self.bytes+=n
        return n
    def close(self):
        if not self.closed:
            try:self.body.close()
            finally:super().close()
class ClosedText(io.TextIOWrapper):
    def close(self):
        try:super().close()
        finally:
            for f in getattr(self,"source_handles",()):f.close()
def csv_stream(raw,handles=()):
    st=ClosedText(io.BufferedReader(raw,buffer_size=1024*1024),
                  encoding="utf-8",newline="",errors="strict")
    st.source_handles=handles
    return csv.DictReader(st,delimiter="\t",quoting=csv.QUOTE_NONE),raw,st
def normalize(obj):return json.loads(json.dumps(obj))
def run(frame,prior,out,cache):
    f=load(frame,FRAME_SHA,"frozen_hwi_537_frame.json")
    old=load(prior,GUILD_SHA,"bird_avonet_guilds.json")
    assert old["split_seed"]==SALT.decode() and old["guild_half_gate"]==[10,3,5]
    assert old["source"]["match"]["HWI_median_matched_external_pool"]==21
    client=source_client()
    cache.mkdir(parents=True,exist_ok=True)
    # Archive inspection established plain .csv, not .csv.gz. A new
    # extraction is required for each job; no original observation file saved.
    tax=cache/"taxa.csv"
    t,b,stream=archived_member(client,"taxa.csv",PLAIN_SIZES["taxa.csv"])
    try:
        with tax.open("wb") as dst:
            while chunk:=stream.read(4*1024*1024):dst.write(chunk)
    finally:stream.close();t.close();b.close()
    assert tax.stat().st_size==PLAIN_SIZES["taxa.csv"]
    def opener(client,name,etag,size):
        if name=="taxa.csv.gz":
            assert etag==TAXA_ETAG and size==PLAIN_SIZES["taxa.csv"]
            return csv_stream(CountedRaw(tax.open("rb")))
        assert name=="observations.csv.gz" and etag==OBS_ETAG and size==PLAIN_SIZES["observations.csv"]
        t,b,s=archived_member(client,"observations.csv",size)
        return csv_stream(CountedRaw(s),(t,b))
    # Adapt only the source input transport and byte counters in the frozen
    # helpers; keep their taxon, observer split, quality and geometry rules.
    cross.open_original_source=opener;cross.TAXA_BYTES=PLAIN_SIZES["taxa.csv"]
    guild.open_original_source=opener;guild.TAXA_BYTES=PLAIN_SIZES["taxa.csv"]
    guild.OBS_BYTES=PLAIN_SIZES["observations.csv"]
    trait_bytes=guild.request(guild.DERIVATIVE,cap=10_000_000)
    assert hashlib.sha256(trait_bytes).hexdigest()==old["source"]["source"]["source_SHA256"],"Trait source changed"
    tr=guild.validate(guild.csv_rows(trait_bytes))
    canonical,_,sha=cross.taxonomy(client)
    assert len(sha)==64
    traits,audit=guild.match(tr,guild.names(client,canonical,sha))
    assert audit==old["source"]["match"],"Archived taxonomy/trait pool differs"
    print("ARCHIVE_TAXONOMY_REPLAY "+json.dumps({"plain_taxa_sha256":sha,"trait_audit":audit}),flush=True)
    rows=f["years"]["2025"]
    groups=defaultdict(set);owner={}
    for r in rows:
        b=(r["continent"],*r["block"])
        for c in key(r):
            assert owner.setdefault(c,b)==b
            groups[b].add(c)
    cells=set(owner);assert len(cells)==498 and len(groups)==72
    full,g,qa,osha=guild.scan(client,canonical,traits,cells)
    assert qa["rows"]==old["source_qa"]["rows"]==288721938 and len(osha)==64
    print("ARCHIVE_OBSERVATION_SCAN "+json.dumps({"plain_observations_sha256":osha,"rows":qa["rows"]}),flush=True)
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
                    for k in guild.GUILDS:
                        if k in GUILDS:continue
                        A=g[y][k].get(a);B=g[y][k].get(b)
                        m=guild.group_pair(A,B) if A is not None and B is not None else None
                        assert normalize(m)==oldrows[p]["guilds"].get(k),("additional guild replay",y,p,k)
                    assert abs(v[0]-v[1]+ref[p]["difference_jaccard"])<1e-12
                rr.append(dict(a=a,b=b,block=block,year=int(y),low=v[0],high=v[1],difference=v[0]-v[1],**z))
        assert sum((tuple(r["a"]),tuple(r["b"])) in ref for r in rr)==537
        result[y]=rr
    common=set.intersection(*({key(r) for r in rr} for rr in result.values()))
    for y in YEARS:result[y]=[r for r in result[y] if key(r) in common]
    ans={"version":"global-hwi-multilag-replay-v1","plain_observations_sha256":osha,"plain_taxa_sha256":sha,"archive_etag":ETAG,
         "plain_member_bytes":PLAIN_SIZES,"original_compressed_observations_sha256":old["obs_sha256"],
         "original_compressed_taxa_sha256":old["taxa_sha256"],"compressed_byte_replay":False,
         "original_boundaries_replayed":537,"original_guild_year_entries_replayed":537*3*2,
         "cells":498,"blocks":72,"pairs":len(common),"qa":qa,
         "method":"Pinned October tar plain members, original AVONET/observer halves, exact original HWI and other guild aggregates on all 537 boundaries (not original compressed-byte replay), original 498 cells, all within-block pairs <=600km with common three-year guild support. No raw taxon or observation data exported.",
         "years":result}
    out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(ans,allow_nan=False))
    print("GLOBAL_MULTILAG_REPLAY "+json.dumps({k:v for k,v in ans.items() if k!="years"},allow_nan=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("frame","prior","out","cache"):p.add_argument("--"+k,type=Path,required=True)
    run(**vars(p.parse_args()))
