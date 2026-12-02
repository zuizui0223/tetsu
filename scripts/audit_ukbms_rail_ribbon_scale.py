#!/usr/bin/env python3
"""Outcome-blind area of mapped-rail ribbons in fixed UKBMS disks."""
import argparse,collections,hashlib,json,math,zipfile
from pathlib import Path
import numpy as np
from shapely.geometry import Point
from shapely.ops import unary_union
from shapely.strtree import STRtree
import audit_ukbms_rail_geometry as uk
import analyze_global_unconditional_railkm_habitat as base

SHA="e7dc9d0b3ff7fbdb9b566f4716e2d708b7c010b555c0a8f6c594f4b17d5ef052"
RADII=(2000,5000)
WIDTHS=(10,50)
CATS=("active_normal","inactive_normal","subway","tram_lightrail","other")
METRICS=(*CATS,"conventional_union","conventional_overlap","all_union")
def check(a,b):
    if isinstance(a,dict):
        if set(a)!=set(b):raise ValueError("Replay dictionary fields changed")
        for k in a:check(a[k],b[k])
    elif isinstance(a,(list,tuple)):
        if len(a)!=len(b):raise ValueError("Replay sequence length changed")
        for x,y in zip(a,b):check(x,y)
    elif isinstance(a,(int,float)) and not isinstance(a,bool):
        if not isinstance(b,(int,float)) or not math.isclose(a,b,rel_tol=1e-10,abs_tol=1e-8):raise ValueError("Replay numeric difference")
    elif a!=b:raise ValueError("Replay metadata mismatch")
def load(p):
    if hashlib.sha256(p.read_bytes()).hexdigest()!=SHA:raise ValueError("Geometry ZIP digest mismatch")
    with zipfile.ZipFile(p) as z:
        n=[x for x in z.namelist() if x.rsplit("/",1)[-1]=="ukbms_rail_geometry.json"]
        if len(n)!=1:raise ValueError("Unexpected original archive member")
        d=json.loads(z.read(n[0]))
    if d["version"]!="ukbms-rail-geometry-support-v1" or len(d["sites"])!=900:raise ValueError("Wrong original frame")
    return d
def source(old):
    p=Path("source/ukbms");p.mkdir(parents=True,exist_ok=True)
    loc,lr=uk.source("locations",p);idx,ir=uk.source("indices",p);known,tr=uk.trait_source()
    rr,qa=uk.select(loc,idx,known)
    check(qa,old["support"]);check(tr,old["trait_source"])
    for label,r in (("locations",lr),("indices",ir)):
        for k in ("csv_sha256","doc_sha256","rows"):check(r[k],old["source_receipts"][label][k])
    if len(rr)!=900:raise ValueError("Frozen source selection drift")
    return rr
def fractions(p,geoms,labels,tree):
    outer=p.buffer(5051,quad_segs=64)
    ids=tree.query(outer,predicate="intersects")
    local={c:[] for c in CATS}
    for i in ids:
        i=int(i)
        g=geoms[i].intersection(outer)
        if not g.is_empty:local[labels[i]].append(g)
    out={}
    for w in WIDTHS:
        unions={c:unary_union([g.buffer(w,quad_segs=8) for g in local[c]]) for c in CATS}
        a,b=(unions[c] for c in CATS[:2])
        unions["conventional_union"]=a.union(b)
        unions["conventional_overlap"]=a.intersection(b)
        unions["all_union"]=unary_union([unions[c] for c in CATS])
        out[str(w)]={}
        for R in RADII:
            disk=p.buffer(R,quad_segs=32)
            q={k:float(g.intersection(disk).area/disk.area) for k,g in unions.items()}
            if not all(0<=v<=1+1e-9 for v in q.values()):raise ValueError("Area fraction outside unit interval")
            check(q[CATS[0]]+q[CATS[1]]-q["conventional_overlap"],q["conventional_union"])
            if q["all_union"]+1e-9<q["conventional_union"]:raise ValueError("Area union identity failed")
            out[str(w)][str(R)]=q
    for R in map(str,RADII):
        for k in METRICS:
            if out["10"][R][k]>out["50"][R][k]+1e-8:raise ValueError("Width nesting failure")
    return out
def describe(x):
    x=np.array(x,float)
    if not len(x):return None
    return {"n":len(x),"mean":float(x.mean()),"median":float(np.median(x)),"q90":float(np.quantile(x,.9)),
            "q95":float(np.quantile(x,.95)),"max":float(x.max()),"zero":int(np.sum(x<=1e-12))}
def summarize(rows):
    groups=collections.defaultdict(list)
    for r in rows:groups[tuple(r["block"])].append(r)
    keep=[r for v in groups.values() if len(v)>=2 for r in v]
    assert len(rows)==900 and len(keep)==884 and sum(len(v)>=2 for v in groups.values())==66
    blocks=sorted(k for k,v in groups.items() if len(v)>=2)
    G=len(blocks);rng=np.random.default_rng(20261202);ix=rng.integers(0,G,(3999,G))
    out={}
    for w in map(str,WIDTHS):
        out[w]={}
        for R in map(str,RADII):
            exposed=[r for r in keep if sum(r["rail_km"][R][c] for c in CATS[:2])>0]
            z={}
            for k in METRICS:
                fn=lambda r:r["area_fraction"][w][R][k]
                a=np.array([np.mean([fn(r) for r in groups[b]]) for b in blocks])
                z[k]={"all":describe([fn(r) for r in rows]),"nonsingleton":describe([fn(r) for r in keep]),
                    "conventional_exposed_nonsingleton":describe([fn(r) for r in exposed]),
                    "equal_block_mean":float(a.mean()),"interval95_block_bootstrap":[float(v) for v in np.quantile(a[ix].mean(1),[.025,.975])]}
            out[w][R]=z
    return out
def main():
    p=argparse.ArgumentParser()
    for k in ("previous","rail-dir","census","status","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();old=load(a.previous);sites=source(old)
    status=json.loads(a.status.read_text())
    if status["source_Overture_release"]!=base.SOURCE_RELEASE:raise ValueError("Wrong rail source")
    paths=base.validate_files(a.rail_dir,json.loads(a.census.read_text()))
    geoms,labels,qa=uk.rail_index(paths,status,base,sites)
    check(qa,old["geometry"])
    replay=uk.attach(sites,geoms,labels)
    lookup={r["ordinal"]:r for r in old["sites"]}
    if len(replay)!=900 or set(lookup)!={r["ordinal"] for r in replay}:raise ValueError("Original geometry site keys changed")
    for r in replay:check(r,lookup[r["ordinal"]])
    check(uk.support(replay),old["result"])
    print(json.dumps({"geometry_replayed":qa,"site_count":len(replay)}),flush=True)
    tree=STRtree(geoms);rows=[]
    for i,(r,q) in enumerate(zip(sites,replay)):
        if r["ordinal"]!=q["ordinal"]:raise ValueError("Site order changed")
        v=fractions(Point(r["x"],r["y"]),geoms,labels,tree)
        rows.append({**q,"area_fraction":v})
        if (i+1)%100==0:print(json.dumps({"site_footprints":i+1}),flush=True)
    ans={"version":"ukbms-rail-ribbon-scale-v1","geometry_sha256":SHA,"original_rail_geometry_replayed":True,
       "geometry":qa,"sites":rows,"summary":summarize(rows),"attribution":old["attribution"],
       "limits":["Union of nominal 10m/50m buffers around mapped centerlines, not true railway footprint or estimated impact width",
                 "Includes mapped grade-separated geometry, not verified surface; BNG polygon buffers approximate circles",
                 "Area fractions only bound hypothetical area-average outcomes bounded in [0,1] with changes restricted to footprint",
                 "Not a bound on biological effects, occupancy, mobility or local sampling; no new biological fit"]}
    uk.write(a.out,ans)
    brief={w:{R:{k:q[k] for k in ("active_normal","inactive_normal","conventional_union","all_union")} for R,q in v.items()} for w,v in ans["summary"].items()}
    print(json.dumps({"version":ans["version"],"geometry_replayed":True,"summary":brief,"limits":ans["limits"]},allow_nan=False),flush=True)
if __name__=="__main__":main()
