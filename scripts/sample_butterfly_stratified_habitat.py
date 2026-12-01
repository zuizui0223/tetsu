#!/usr/bin/env python3
"""Outcome-blind cell-stratified satellite measurement on fixed butterfly geography."""
import argparse, collections, hashlib, json, math, random, sys, zipfile
from pathlib import Path
import numpy as np
SEED="tetsu-butterfly-stratified-habitat-20261201-v1"
CATS=("active_normal","inactive_normal")
CAP=200
N=8
PROPOSALS=64
MIN_KM=8.
SEPARATION_M=1000.
METRICS=("all_edge","natural_edge","dependent_edge","built_center","tree_center")
FRAME_SHA="79333ca52331b5f5bc8c35014c420d918185b44d3f8097607ccf053f235bb65f"
X0=-17400000; Y0=-7400000; X1=17400000; Y1=7400000; W=100000
def read(p):return json.loads(Path(p).read_text())
def write(p,z):
    p=Path(p);p.parent.mkdir(parents=True,exist_ok=True)
    p.write_text(json.dumps(z,allow_nan=False))
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def seed(*k):return hashlib.sha256((SEED+"|"+json.dumps(k,sort_keys=True)).encode()).hexdigest()
def cell(x,y):
    if not (math.isfinite(x) and math.isfinite(y) and X0<=x<X1 and Y0<=y<Y1):return None
    return int((x-X0)//W),int((y-Y0)//W)
def block(r):return (r["continent"],tuple(r["block"]) if isinstance(r["block"],list) else r["block"])
def frame(p):
    if digest(p)!=FRAME_SHA:raise ValueError("frozen frame ZIP mismatch")
    with zipfile.ZipFile(p) as z:
        n=[s for s in z.namelist() if s.endswith("butterfly_habitat_frames.json")]
        if len(n)!=1:raise ValueError("frame archive members")
        d=json.loads(z.read(n[0]))
    assert d["version"]=="butterfly-habitat-frames-v1"
    r=d["frames"]["100km_50"]
    assert len(r)==513 and len({block(v) for v in r})==42
    rr={tuple(v["cell"]):v for v in r if v["active_km"]>0 and v["inactive_km"]>0}
    assert len(rr)==500
    return rr
def intervals(r,cat,base):
    bounds={0.,1.}
    for rule in r.get("rail_flags") or ():
        if not isinstance(rule,dict):raise ValueError("invalid rule")
        if rule.get("between") is not None:
            a,b=map(float,rule["between"])
            if not 0<=a<b<=1:raise ValueError("invalid scope")
            bounds.update((a,b))
    x=sorted(bounds)
    return [(a,b) for a,b in zip(x,x[1:])
        if base.point_state(cat,base.original_rail_flags_at_fraction(r.get("rail_flags"),(a+b)/2))=="surface_candidate"]
def choose_cells(fr,lengths):
    eligible=[k for k in fr if min(lengths.get((k,c),0.) for c in CATS)>=MIN_KM*1000]
    by=collections.defaultdict(list)
    for k in eligible:by[block(fr[k])].append(k)
    order=sorted(by,key=lambda k:seed("block",k))
    for k in order:by[k].sort(key=lambda c:seed("cell",c))
    selected=[]
    for j in range(max(map(len,by.values()),default=0)):
        for k in order:
            if j<len(by[k]):selected.append(by[k][j])
            if len(selected)==CAP:return eligible,selected
    return eligible,selected
def support(rows,count):
    z={}
    for n in (1,2,4,8):
        rr=[r for r in rows if all(r["status"][c][count]>=n for c in CATS)]
        z[str(n)]={"cells":len(rr),"blocks":len({block(r) for r in rr})}
    return z
def geometry(a,base):
    from pyproj import Transformer,Geod
    from shapely import wkb
    fr=frame(a.frames_zip);status=read(a.status);assert status["source_Overture_release"]==base.SOURCE_RELEASE
    paths=base.validate_files(a.rail_dir,read(a.census))
    tf=Transformer.from_crs(4326,6933,always_xy=True);geo=Geod(ellps="WGS84")
    pools=collections.defaultdict(list);length=collections.Counter()
    count=collections.Counter();total=collections.Counter();whole=collections.Counter()
    qa=collections.Counter()
    for r in base.stream_source_rails(paths):
        qa["source_rows"]+=1;c=base.category(r)
        if c not in base.CATEGORIES:continue
        shape,L=base.seg_m(r,geo);count[c]+=1;total[c]+=L
        if c not in CATS or L<=0:continue
        x0,y0,x1,y1=shape.bounds
        if x1-x0>180 or max(abs(y0),abs(y1))>75:continue
        lo=tf.transform(x0,y0);hi=tf.transform(x1,y1);k=cell(*lo)
        if k is None or k!=cell(*hi) or k not in fr:continue
        q=(k,c);whole[q]+=L
        for u,v in intervals(r,c,base):
            d=(v-u)*L
            if d>0:
                pools[q].append((bytes(r["geometry"]),L,u,v,d))
                length[q]+=d
    assert qa["source_rows"]==2054855
    for c in base.CATEGORIES:
        if count[c]!=status["segments"][c] or abs(total[c]/1000-status["total_km"][c])>.04:
            raise ValueError("full mapped length census drift")
    for k,r in fr.items():
        for c,name in zip(CATS,("active_km","inactive_km")):
            if whole[k,c]/1000>r[name]+.05:raise ValueError("whole-cell length exceeds original mapped length")
            if length[k,c]>whole[k,c]+1e-6:raise ValueError("surface interval length exceeds whole length")
    eligible,selected=choose_cells(fr,length)
    candidates=[];rows=[]
    for k in selected:
        r=fr[k];rec={"cell":list(k),"continent":r["continent"],"block":r["block"],"status":{}}
        for c in CATS:
            q=(k,c);p=pools[q];acc=np.cumsum([x[4] for x in p])
            if not math.isclose(float(acc[-1]),length[q],abs_tol=.01):raise ValueError("cumulative length")
            rng=random.Random(seed("proposal",k,c))
            points=[];why=collections.Counter();accepted=0;examined=0
            for draw in range(PROPOSALS):
                t=rng.random()*float(acc[-1]);i=int(np.searchsorted(acc,t,side="right"))
                raw,L,u,v,d=p[i];left=float(acc[i-1]) if i else 0.
                f=u+(t-left)/L
                if not u<=f<=v+1e-10:raise ValueError("proposal fraction")
                shape=wkb.loads(raw);xy=base.true_WGS84_geodesic_at(shape,min(v,f),geo)
                examined+=1
                if cell(*tf.transform(*xy))!=k:why["center_outside_cell"]+=1;continue
                if any(abs(geo.inv(*xy,*z)[2])<SEPARATION_M for z in points):
                    why["too_close_same_status"]+=1;continue
                coords,reason=base.coordinates(shape,xy)
                if coords is None:why[reason]+=1;continue
                points.append(xy)
                candidates.append({"cell":list(k),"status":c,"index":accepted,"coords":coords})
                accepted+=1
                if accepted==N:break
            rec["status"][c]={"geometry_n":accepted,"examined":examined,"rejections":dict(why),
                    "eligible_km":length[q]/1000,"whole_contained_km":whole[q]/1000,"eligible_intervals":len(p)}
        rows.append(rec)
    sel=set(selected)
    allrows=[{"cell":list(k),"continent":r["continent"],"block":r["block"],"selected":k in sel,
        "status":{c:{"mapped_km":r[name],"whole_contained_km":whole[k,c]/1000,"eligible_km":length[k,c]/1000,
                    "eligible_intervals":len(pools.get((k,c),[]))} for c,name in zip(CATS,("active_km","inactive_km"))}} for k,r in sorted(fr.items())]
    qa={"frame_cells":len(fr),"length_eligible_cells":len(eligible),"length_eligible_blocks":len({block(fr[k]) for k in eligible}),
        "selected_cells":len(selected),"selected_blocks":len({block(fr[k]) for k in selected}),"selected_by_continent":dict(collections.Counter(fr[k]["continent"] for k in selected)),
        "geometry_points":len(candidates),"geometry_support":support(rows,"geometry_n"),
        "eligible_length_km":{c:sum(length[k,c] for k in fr)/1000 for c in CATS},
        "whole_cell_length_km":{c:sum(whole[k,c] for k in fr)/1000 for c in CATS}}
    plan={"version":"butterfly-stratified-habitat-geometry-v1","seed":SEED,"frame_sha256":FRAME_SHA,
          "qa":qa,"all_frame_cells":allrows,"selected":rows,
          "limits":"Whole-segment-contained conservative pool, scoped surface candidates, 1km same-status thinning, up to 64 proposals/side. Equal-cell stratified sample, not all global rail-km. No satellite/biological outcomes used."}
    write(a.geometry_out,plan)
    write(a.private_points,{"geometry_sha256":digest(a.geometry_out),"points":candidates})
    print(json.dumps({"geometry_result":qa},allow_nan=False),flush=True)
def summarize(rows):
    rr=[r for r in rows if all(r["status"][c]["measured_n"]==N for c in CATS)]
    groups=collections.defaultdict(list)
    for r in rr:groups[block(r)].append(r)
    out={"cells":len(rr),"blocks":len(groups)}
    if len(rr)<100 or len(groups)<20:return dict(out,status="insufficient_fixed_support")
    keys=sorted(groups);rng=np.random.default_rng(20261201);ix=rng.integers(0,len(keys),size=(3999,len(keys)))
    effects={}
    for m in METRICS:
        d=np.array([np.mean([r["status"][CATS[0]]["means"][m]-r["status"][CATS[1]]["means"][m] for r in groups[k]]) for k in keys])
        effects[m]={"estimate":float(d.mean()),"interval95_block_bootstrap":np.quantile(d[ix].mean(axis=1),[.025,.975]).tolist()}
    return dict(out,status="estimated",effects=effects)
def raster(a,base):
    import rasterio
    import analyze_global_railkm_context_decomposition as context
    g=read(a.geometry_out);p=read(a.private_points)
    assert p["geometry_sha256"]==digest(a.geometry_out) and g["version"]=="butterfly-stratified-habitat-geometry-v1"
    rows={tuple(r["cell"]):r for r in g["selected"]}
    for r in rows.values():
        for c in CATS:r["status"][c].update(measured_n=0,sums={m:0. for m in METRICS},sums_sq={m:0. for m in METRICS},errors={})
    seen=set();tiles=base.cover.Tiles()
    try:
        with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR",GDAL_HTTP_TIMEOUT="45",GDAL_HTTP_MAX_RETRY="1",CPL_VSIL_CURL_ALLOWED_EXTENSIONS=".tif"):
            for i,z in enumerate(sorted(p["points"],key=lambda q:(q["cell"],q["status"],q["index"]))):
                key=tuple(z["cell"]),z["status"],z["index"]
                if key in seen:raise ValueError("duplicate frozen point")
                seen.add(key);s=rows[key[0]]["status"][key[1]]
                try:
                    v=context.vals({"measurement":base.classify(tiles,z["coords"])})
                    s["measured_n"]+=1
                    for m in METRICS:s["sums"][m]+=v[m];s["sums_sq"][m]+=v[m]**2
                except Exception as e:
                    typ=type(e).__name__;s["errors"][typ]=s["errors"].get(typ,0)+1
                if (i+1)%200==0:print(json.dumps({"attempted":i+1,"measured":sum(r["status"][c]["measured_n"] for r in rows.values() for c in CATS),"tiles":len(tiles.receipts)}),flush=True)
    finally:tiles.close()
    for r in rows.values():
        for c in CATS:
            s=r["status"][c];n=s["measured_n"]
            assert n+sum(s["errors"].values())==s["geometry_n"]
            s["means"]={m:s["sums"][m]/n for m in METRICS} if n else None
    rr=list(rows.values())
    qa={"selected_cells":len(rr),"attempts":len(seen),"measured_points":sum(r["status"][c]["measured_n"] for r in rr for c in CATS),
        "measured_support":support(rr,"measured_n"),"source_tiles":len(tiles.receipts)}
    out={"version":"butterfly-stratified-habitat-v1","geometry_sha256":digest(a.geometry_out),"qa":qa,"physical_contrast":summarize(rr),
         "cells":rr,"tile_receipts":tiles.receipts,"limits":"New direct physical habitat measurement, no biological regression. 2021 image/2026 map; no real operation, closure timing, control transects or local butterfly use. Complete-case conditional sample; thinning and whole-cell pool not representative of all rail. Eight transects per side not guaranteed precise cell-level proportions."}
    write(a.out,out)
    print(json.dumps({"raster_result":qa,"physical_contrast":out["physical_contrast"]},allow_nan=False),flush=True)
def main():
    p=argparse.ArgumentParser()
    p.add_argument("mode",choices=("geometry","raster"))
    for k in ("edge-scripts","helper-scripts","frames-zip","rail-dir","census","status","geometry-out","private-points","out"):p.add_argument("--"+k,type=Path)
    a=p.parse_args()
    sys.path[:0]=[str(a.edge_scripts.resolve()),str(a.helper_scripts.resolve())]
    import analyze_global_unconditional_railkm_habitat as base
    if a.mode=="geometry":geometry(a,base)
    else:raster(a,base)
if __name__=="__main__":main()
