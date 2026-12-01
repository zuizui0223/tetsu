#!/usr/bin/env python3
"""Single transect per frozen rail center, using nearest elementary segment.
Retrospective geometry-support diagnostic, not independent replication."""
import argparse, json, math, hashlib, zipfile
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
from pyproj import Transformer
from shapely.geometry import Point, LineString
from shapely.ops import transform, unary_union
import rasterio
import analyze_paired_rail_forest_edge as old
import analyze_world_railstatus_local_worldcover as prior
import audit_world_railstatus_local_pair_support as geom

OLD_HASH="244141adba644c1bafc8c9bda132a8a939129f96db6b4aaa0bf7f1e6021878e2"
MAX_DISTANCE=2.
MIN_SEGMENT=1.
MAX_AXIAL_ANGLE=45.

def tangent(lines):
    p=Point(0,0)
    nearby=[]
    for g in lines:
        if g.distance(p)>MAX_DISTANCE:continue
        xy=list(g.coords)
        for a,b in zip(xy,xy[1:]):
            dx,dy=b[0]-a[0],b[1]-a[1]
            length=math.hypot(dx,dy)
            if length<MIN_SEGMENT:continue
            seg=LineString([a,b])
            d=seg.distance(p)
            if d>MAX_DISTANCE:continue
            ux,uy=dx/length,dy/length
            if ux<0 or (ux==0 and uy<0):ux,uy=-ux,-uy
            nearby.append((d,-length,ux,uy))
    if not nearby:return None,"no_eligible_elementary_segment"
    _,_,ux,uy=min(nearby)
    # Axial angle: opposite directions represent the same tangent.
    for _,_,vx,vy in nearby:
        angle=math.degrees(math.acos(min(1.,abs(ux*vx+uy*vy))))
        if angle>MAX_AXIAL_ANGLE+1e-9:return None,"ambiguous_tangent"
    return (ux,uy),"complete"

def layout(xy,cat,lines):
    lon,lat=xy
    fwd=Transformer.from_crs(4326,f"+proj=aeqd +lat_0={lat} +lon_0={lon} +datum=WGS84 +units=m +no_defs",always_xy=True)
    rev=Transformer.from_crs(fwd.target_crs,4326,always_xy=True)
    local=[(c,transform(fwd.transform,g)) for c,g in lines]
    own=[p for c,g in local if c==cat for p in old.line_parts(g)]
    if not own:return None,"no_matching_line"
    direction,reason=tangent(own)
    if direction is None:return None,reason
    ux,uy=direction;vx,vy=-uy,ux
    rail=unary_union([g for c,g in local])
    out={}
    for label,offset in (("rail",0),("control_left",-old.CONTROL),("control_right",old.CONTROL)):
        z=[(vx*(b+offset),vy*(b+offset)) for b in old.CROSS]
        if label!="rail" and rail.distance(LineString(z))<old.MIN_CONTROL_CLEARANCE:continue
        out[label]=[rev.transform(x,y) for x,y in z]
    return out,"complete"

def measure(tiles,coords):
    # Reuse exact original raster reader, nine unique locations, not 27
    # independent observations; replicate only for API shape compatibility.
    v=old.read_classes(tiles,coords*3)
    assert np.array_equal(v[0],v[1]) and np.array_equal(v[1],v[2])
    l=np.isin(v[0,:3],list(old.FOREST)).sum()>=2
    r=np.isin(v[0,6:],list(old.FOREST)).sum()>=2
    out={}
    for d,opening in (("all_open",old.OPEN),("natural_open",old.NAT_OPEN)):
        q=old.classify(v,opening)
        q["both_forested"]=float(l and r)
        out[d]=q
    return out

def read_previous(p):
    b=p.read_bytes()
    if hashlib.sha256(b).hexdigest()!=OLD_HASH:raise ValueError("Original artifact digest mismatch")
    with zipfile.ZipFile(p) as z:
        names=[n for n in z.namelist() if n.rsplit("/",1)[-1]=="direct_forest_edge.json"]
        if len(names)!=1:raise ValueError("Unexpected previous archive")
        d=json.loads(z.read(names[0]))
    if d["version"]!="paired-rail-forest-edge-v1" or len(d["rows"])!=126:raise ValueError("Original pair artifact changed")
    replay=old.evaluate(d["rows"])
    if replay["both_rail"]!=78 or replay["both_controls_each_side"]!=55:raise ValueError("Previous support changed")
    for label,metrics in replay["effects"].items():
        for k,contrasts in metrics.items():
            for name,q in contrasts.items():
                a=d["result"]["effects"][label][k][name]
                if a["pairs"]!=q["pairs"] or a["blocks"]!=q["blocks"] or a["status"]!=q["status"]:raise ValueError("Prior support replay failure")
                if abs(a["estimate"]-q["estimate"])>1e-10 or max(abs(x-y) for x,y in zip(a["interval95_approx"],q["interval95_approx"]))>1e-10:raise ValueError("Previous estimate replay failure")
    return d

def audit(rows,previous,central):
    maps=[{r["draw"]:r for r in rr} for rr in (rows,previous,central)]
    assert len(maps[0])==126 and set(maps[0])==set(maps[1])==set(maps[2])
    for k in maps[0]:
        assert all(m[k]["block1000"]==maps[0][k]["block1000"] for m in maps)
    ok=lambda r:all("rail" in r[s] for s in ("active","inactive"))
    ctrl=lambda r:ok(r) and all(all(z in r[s] for z in ("control_left","control_right")) for s in ("active","inactive"))
    out={}
    for name,gate in (("paired",ok),("with_controls",ctrl)):
        common=[k for k in maps[0] if all(gate(m[k]) for m in maps)]
        newonly=[k for k in maps[0] if gate(maps[0][k]) and not gate(maps[1][k])]
        oldonly=[k for k in maps[0] if gate(maps[1][k]) and not gate(maps[0][k])]
        def contrast(r,d,metric):
            f=lambda s,z:r[s][z][d][metric]
            v=f("active","rail")-f("inactive","rail")
            if name=="with_controls":
                v-=sum(f("active",z)-f("inactive",z) for z in ("control_left","control_right"))/2
            return v
        def s(keys,fn):
            return old.summary([(tuple(maps[0][k]["block1000"]),fn(k)) for k in keys])
        dct={"common":len(common),"new_only":len(newonly),"old_only":len(oldonly),"effects":{}}
        for d in ("all_open","natural_open"):
            for metric in ("any_edge","two_sided","one_sided","forest_available","built_center"):
                f=lambda j,k:contrast(maps[j][k],d,metric)
                dct["effects"][d+"_"+metric]={
                    "old_three_common":s(common,lambda k:f(1,k)),
                    "old_center_common":s(common,lambda k:f(2,k)),
                    "new_center_common":s(common,lambda k:f(0,k)),
                    "center_vs_three_paired_change":s(common,lambda k:f(2,k)-f(1,k)),
                    "new_vs_old_center_paired_change":s(common,lambda k:f(0,k)-f(2,k)),
                    "new_only":s(newonly,lambda k:f(0,k))}
        out[name]=dct
    return out

def selftest():
    old.selftest()
    p=LineString([(0,0),(3,0)])
    d,reason=tangent([p]);assert reason=="complete" and d==(1.,0.)
    assert tangent([p,LineString([(0,0),(0,3)])])[1]=="ambiguous_tangent"
    assert tangent([p,LineString([(0,0),(-3,0)])])[1]=="complete"
    assert tangent([LineString([(0,3),(3,3)])])[1]=="no_eligible_elementary_segment"
    print("elementary-segment tangent tests passed",flush=True)

def main():
    p=argparse.ArgumentParser()
    for k in ("rail-dir","census","status","previous","out"):p.add_argument("--"+k,type=Path)
    p.add_argument("--self-test",action="store_true")
    a=p.parse_args();selftest()
    if a.self_test:return
    previous=read_previous(a.previous)
    status=json.loads(a.status.read_text())
    if status["source_Overture_release"]!=geom.SOURCE_RELEASE or not status["version"].startswith("railstatus-v1"):raise ValueError("Wrong rail source")
    paths=geom.validate_files(a.rail_dir,json.loads(a.census.read_text()))
    pairs,local,qa=prior.frozen_points(paths,status)
    if len(pairs)!=126 or {r["draw"] for r in pairs}!={r["draw"] for r in previous["rows"]}:raise ValueError("Pair frame failed replay")
    oldrows={r["draw"]:r for r in previous["rows"]}
    tiles=prior.Tiles();rows=[];central=[];counts=Counter()
    try:
        with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR",GDAL_HTTP_TIMEOUT="45",GDAL_HTTP_MAX_RETRY="1",CPL_VSIL_CURL_ALLOWED_EXTENSIONS=".tif"):
            for pair in pairs:
                row={"draw":pair["draw"],"block1000":[k//10 for k in pair["block100"]]}
                prev=oldrows[pair["draw"]]
                if row["block1000"]!=prev["block1000"]:raise ValueError("Block changed")
                mid=dict(row)
                for side,cat in (("active",geom.ACTIVE),("inactive",geom.INACTIVE)):
                    row[side]={};mid[side]={}
                    pos,reason=layout(pair[side],cat,local[pair["draw"]])
                    counts[side+":"+reason]+=1
                    if pos is not None:
                        for label,coords in pos.items():
                            try:row[side][label]=measure(tiles,coords)
                            except Exception as e:counts[side+":"+label+":"+type(e).__name__]+=1
                    # Original central transect only on its existing support,
                    # to separate tangent change from longitudinal averaging.
                    if prev[side]:
                        orig,why=old.layout(pair[side],cat,local[pair["draw"]])
                        if orig is None:raise ValueError("Original geometry failed replay")
                        for label in prev[side]:
                            try:mid[side][label]=measure(tiles,orig[label][9:18])
                            except Exception as e:counts["old_center:"+side+":"+label+":"+type(e).__name__]+=1
                rows.append(row);central.append(mid)
                if len(rows)%16==0:print(json.dumps({"progress":len(rows),"counts":dict(counts)}),flush=True)
    finally:tiles.close()
    common_tiles=set(previous["tile_receipts"])&set(tiles.receipts)
    for key in common_tiles:
        for attr in ("bytes","etag","last_modified"):
            if previous["tile_receipts"][key][attr]!=tiles.receipts[key][attr]:raise ValueError("Source tile receipt changed")
    result=old.evaluate(rows);comparison=audit(rows,previous["rows"],central)
    # Joint forest availability, not post-outcome sample selection.
    ok=[r for r in rows if all("rail" in r[s] for s in ("active","inactive"))]
    extra={}
    for d in ("all_open","natural_open"):
        extra[d]=old.summary([(tuple(r["block1000"]),r["active"]["rail"][d]["both_forested"]-r["inactive"]["rail"][d]["both_forested"]) for r in ok])
    out={"version":"paired-rail-single-transect-v2","geometry":qa,"counts":dict(counts),"tile_receipts":tiles.receipts,"common_source_tiles":len(common_tiles),"original_artifact_replay":True,"result":result,"common_support_diagnostic":comparison,"both_forested_flank_difference":extra,"rows":rows,"old_center_rows":central,
      "limits":["Same 126 conditional pairs; method sensitivity, not independent replication","Single transect trades longitudinal averaging for geometry retention; no threshold optimization","2021 satellite versus 2026 rail map, no actual closure dates","Controls not screened against roads; no road comparison","Class geometry proxy, not biological edge use or causal recovery"]}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,allow_nan=False));print(json.dumps({k:out[k] for k in ("result","common_support_diagnostic","both_forested_flank_difference","counts","common_source_tiles","original_artifact_replay")},allow_nan=False),flush=True)
if __name__=="__main__":main()
