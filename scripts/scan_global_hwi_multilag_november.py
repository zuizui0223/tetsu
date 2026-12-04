"""New-snapshot multi-lag bird similarity in the fixed 498-cell HWI frame.
No raw coordinates, observer IDs, taxon IDs or lists leave the runner.
Original October snapshot identity is not silently replaced: November pinned
bytes and SHA are verified, and adjacent old outcome changes reported.
"""
import argparse,csv,gzip,hashlib,io,json,math,time
from collections import Counter,defaultdict
from itertools import combinations
from pathlib import Path
from pyproj import Transformer
import numpy as np
import scan_fullworld_2025_iNat_plant_macro_grid_v369 as source
import scan_world_railstatus_cross_taxa as taxonomy
import scan_world_railstatus_bird_avonet_guilds as guild
import scan_world_railstatus_bird_conditional_hwi as cond
from scan_world_railstatus_observer_split_beta import bucket,add,split_counts,eligible
from analyze_hwi_centre_state_annual_bridge import load,FRAME_SHA,YEARS,key
from analyze_hwi_rail_axial_orientation import direction

PIN={"taxa.csv.gz":("cb790c5b804ca6f5327f09b0fa705bb7",40348764,"2026-11-27T23:32:26+00:00","5f6da0abd757044c140f82b909aa2dde6bf80bcfec05a96fd8638684fb71d69c"),
     "observations.csv.gz":("402c6f958d082b143c57ded2fdf89fd9-27",13930099036,"2026-11-27T22:53:40+00:00","f3f7984f5e67990608e6e596bfc8fe578196c09cb7fb9e8e85f978136258c96e")}
HWI=("low_HWI","high_HWI")
def head(client,k):
    a=client.head_object(Bucket=source.S3,Key=k)
    return a["ETag"].strip('"'),int(a["ContentLength"]),a["LastModified"].isoformat(),a.get("VersionId")
def verify_head(client,k):
    h=head(client,k)
    if h[:3]!=PIN[k][:3] or h[3]!="null":
        raise ValueError("Pinned November source unavailable: "+k+" "+str(h))
def open_nov(client,k,etag,n):
    verify_head(client,k)
    assert (etag,n)==PIN[k][:2]
    r=client.get_object(Bucket=source.S3,Key=k,IfMatch='"'+etag+'"')
    assert r["ETag"].strip('"')==etag and int(r["ContentLength"])==n and r.get("VersionId")=="null"
    raw=source.HashReader(r["Body"])
    stream=io.TextIOWrapper(gzip.GzipFile(fileobj=raw),encoding="utf-8",newline="",errors="strict")
    return csv.DictReader(stream,delimiter="\t",quoting=csv.QUOTE_NONE),raw,stream
def install(client):
    for k in PIN:verify_head(client,k)
    for m in (source,taxonomy,guild,cond):
        m.open_original_source=open_nov
        for prefix,k in (("TAXA","taxa.csv.gz"),("OBS","observations.csv.gz")):
            setattr(m,prefix+"_ETAG",PIN[k][0]);setattr(m,prefix+"_BYTES",PIN[k][1])

def frame_pairs(f):
    groups=defaultdict(set);owner={}
    for r in f["years"][YEARS[0]]:
        b=(r["continent"],*r["block"])
        for c in key(r):
            groups[b].add(c);assert owner.setdefault(c,b)==b
    assert len(groups)==72 and len(owner)==498
    pairs=[]
    for b,cells in sorted(groups.items()):
        for a,c in combinations(sorted(cells),2):
            z=direction(a,c)
            if z["km"]<=600:
                pairs.append((b,a,c))
    assert set(key(r) for r in f["years"][YEARS[0]])<={(a,b) for _,a,b in pairs}
    return owner,pairs

def scan(client,canonical,trait,cells):
    tf=Transformer.from_crs(4326,6933,always_xy=True)
    rr,raw,stream=open_nov(client,"observations.csv.gz",PIN["observations.csv.gz"][0],PIN["observations.csv.gz"][1])
    fields=set(rr.fieldnames or [])
    assert {"observer_id","latitude","longitude","positional_accuracy","taxon_id","quality_grade","observed_on"}<=fields
    assert not fields&{"geoprivacy","coordinates_obscured","taxon_geoprivacy"}
    data={y:{g:defaultdict(bucket) for g in HWI} for y in YEARS}
    qa=Counter();start=time.monotonic()
    try:
        for r in rr:
            qa["rows"]+=1
            if qa["rows"]%10_000_000==0:print(json.dumps({"scan":dict(qa),"seconds":round(time.monotonic()-start,1)}),flush=True)
            y=r["observed_on"][:4]
            if y not in YEARS or not r["observed_on"].startswith(y+"-") or r["quality_grade"].strip().lower().replace(" ","_").replace("-","_")!="research":continue
            try:hit=canonical.get(int(r["taxon_id"]))
            except (ValueError,TypeError):continue
            if hit is None or hit[0]!="birds":continue
            gs=trait.get(hit[1],())
            if not gs:continue
            try:u=float(r["positional_accuracy"]);lon=float(r["longitude"]);lat=float(r["latitude"])
            except (ValueError,TypeError):continue
            if not math.isfinite(u) or not 0<=u<=source.MAX_UNCERT_M:continue
            k=source.source_coarse_cell(lon,lat,tf,200000)
            if k not in cells:continue
            o=int(r["observer_id"]) if r["observer_id"] else None
            assert len(gs)==1
            add(data[y][gs[0]][k],hit[1],o);qa[y+"_matched_records"]+=1
    finally:stream.close()
    assert qa["rows"]==293598420 and raw.bytes==PIN["observations.csv.gz"][1]
    assert raw.hash.hexdigest()==PIN["observations.csv.gz"][3]
    for k in PIN:verify_head(client,k)
    return data,dict(qa)
def build(data,pairs):
    out={};supported=None
    for y in YEARS:
        a=[]
        for block,x,z in pairs:
            row={"a":x,"b":z,"block":block,"guilds":{}}
            for g in HWI:
                p,q=(data[y][g].get(k) for k in (x,z))
                v=guild.group_pair(p,q) if p is not None and q is not None else None
                if v is None:break
                row["guilds"][g]=v
            if len(row["guilds"])==2:a.append(row)
        out[y]=a
        ks={key(r) for r in a};supported=ks if supported is None else supported&ks
    return {y:[r for r in a if key(r) in supported] for y,a in out.items()},{y:len(a) for y,a in out.items()}
def run(frame,out,preflight):
    f=load(frame,FRAME_SHA,"frozen_hwi_537_frame.json")
    cells,pairs=frame_pairs(f)
    client=source.source_client()
    actual={k:head(client,k) for k in PIN}
    ready=all(actual[k][:3]==PIN[k][:3] and actual[k][3]=="null" for k in PIN)
    pre={"version":"november-hwi-multilag-preflight-v1","candidate_pairs":len(pairs),
         "cells":len(cells),"blocks":len(set(cells.values())),"source_head":actual,
         "november_source_available":ready,"frame_sha256":FRAME_SHA}
    preflight.parent.mkdir(parents=True,exist_ok=True)
    preflight.write_text(json.dumps(pre,indent=2,allow_nan=False))
    print("MULTILAG_PREFLIGHT "+json.dumps(pre,allow_nan=False),flush=True)
    if not ready:return
    install(client)
    canonical,_,sha=taxonomy.taxonomy(client)
    assert sha==PIN["taxa.csv.gz"][3]
    raw=guild.request(guild.DERIVATIVE,cap=10_000_000)
    assert hashlib.sha256(raw).hexdigest()==cond.SOURCE_SHA
    trait0,qa=guild.match(guild.validate(guild.csv_rows(raw)),guild.names(client,canonical,sha))
    # Fixed 21 cut from October; recalculate from exact AVONET table, never
    # re-estimate the HWI threshold on the updated taxon pool.
    n=guild.names(client,canonical,sha)
    trait={}
    for r in guild.validate(guild.csv_rows(raw)):
        ids=n.get(guild.norm(r["Species1"]),[])
        v=guild.num(r["Hand-Wing.Index"])
        if len(ids)==1 and v is not None and 0<=v<=100:
            trait[ids[0]]=(HWI[int(v>=21)],)
    assert len(trait)>=7000
    del n,trait0
    data,scanqa=scan(client,canonical,trait,cells)
    rows,annual=build(data,pairs)
    a=rows[YEARS[0]];assert all(len(rows[y])==len(a) for y in YEARS)
    old={y:{key(r):-r["difference_jaccard"] for r in f["years"][y]} for y in YEARS}
    replay={}
    for y in YEARS:
        vals=[]
        for r in rows[y]:
            k=key(r)
            if k not in old[y]:continue
            low,high=[np.mean([r["guilds"][g]["split_similarity"][i]["jaccard"] for i in ("01","10")]) for g in HWI]
            vals.append(low-high-old[y][k])
        replay[y]={"old_adjacent_pairs":len(vals),"mean_change":float(np.mean(vals)) if vals else None,
                   "mean_absolute_change":float(np.mean(np.abs(vals))) if vals else None}
    ans={"version":"november-hwi-multilag-v1","frame_sha256":FRAME_SHA,"source":PIN,
         "scan":scanqa,"source_match":qa,"HWI_threshold":21.0,"candidate_pairs":len(pairs),
         "annual_eligible":annual,"common_pairs":len(a),"common_blocks":len({tuple(r["block"]) for r in a}),
         "old_adjacent_change":replay,"pairs":rows,"limits":["November snapshot, not exact October replay or independent field observations","fixed original 498 cells and geographic blocks; within-block <=600km","original observer disjoint halves and 10/3/5 guild gate all years","no raw species, observer or location identifiers exported; no movement inference"]}
    out.parent.mkdir(parents=True,exist_ok=True)
    out.write_text(json.dumps(ans,allow_nan=False))
    print("MULTILAG_SCAN "+json.dumps({k:v for k,v in ans.items() if k!="pairs"},allow_nan=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("frame","out","preflight"):p.add_argument("--"+k,type=Path,required=True)
    run(**vars(p.parse_args()))
