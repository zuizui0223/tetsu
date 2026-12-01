#!/usr/bin/env python3
"""Fixed global railway probability-sample local background contrast."""
import argparse, collections, hashlib, json, math, statistics, zipfile
from pathlib import Path
import numpy as np
from pyproj import Transformer
from shapely.geometry import LineString
from shapely.ops import transform,unary_union
import rasterio
import analyze_global_unconditional_railkm_habitat as base
import analyze_paired_rail_forest_edge as edge
import analyze_world_railstatus_local_worldcover as cover
import audit_world_railstatus_local_pair_support as geo
import analyze_global_railkm_context_decomposition as audit
CATS=base.CATS
METRICS=("built_center","all_edge","natural_edge","dependent_edge","tree_center")
NBOOT=1999

def controls(row,lines):
    coords=row["coords"]
    lon,lat=coords[4]
    f=Transformer.from_crs(4326,f"+proj=aeqd +lat_0={lat} +lon_0={lon} +datum=WGS84 +units=m +no_defs",always_xy=True)
    inv=Transformer.from_crs(f.target_crs,4326,always_xy=True)
    x,y=f.transform(*coords[-1]);L=math.hypot(x,y)
    if abs(L-150.)>1e-5:raise ValueError("Original transect direction changed")
    ux,uy=x/L,y/L
    for p,b in zip(coords,edge.CROSS):
        q=f.transform(*p)
        if math.hypot(q[0]-ux*b,q[1]-uy*b)>1e-5:raise ValueError("Original transect replay failed")
    rail=unary_union([transform(f.transform,g) for _,g in lines])
    if rail.is_empty or rail.distance(LineString([f.transform(*q) for q in coords]))>2:raise ValueError("Original mapped rail absent")
    out=[]
    for s in (-500.,500.):
        z=[(ux*(s+b),uy*(s+b)) for b in edge.CROSS]
        if rail.distance(LineString(z))<100:return None,"control_intersects_rail_buffer"
        out.append([inv.transform(*p) for p in z])
    return out,"complete_geometry"

def metric(m,k):
    a,b=m["all_open"],m["natural_open"]
    if k=="built_center":return a["built_center"]
    if k=="tree_center":return a["center_tree_majority"]
    if k=="all_edge":return a["any_edge"]
    if k=="natural_edge":return b["any_edge"]
    if k=="dependent_edge":return a["any_edge"]-b["any_edge"]
    raise ValueError("Unknown metric")

def vals(r,k):
    a=metric(r["measurement"],k)
    b=statistics.mean(metric(x,k) for x in r["controls"])
    return (a,b,a-b)

def compare(groups,k):
    a,b=(groups[c] for c in CATS)
    out={"n":[len(a),len(b)],"blocks":[len({tuple(r["block1000"]) for r in rr}) for rr in (a,b)]}
    if min(out["n"])<100 or min(out["blocks"])<20:return dict(out,status="insufficient_support")
    result={}
    for i,label in enumerate(("rail","control","excess")):
        fn=lambda r:vals(r,k)[i]
        means=[statistics.mean(map(fn,rr)) for rr in (a,b)]
        diff=means[0]-means[1]
        h,G=base.block_ci([(1,a,fn),(-1,b,fn)])
        result[label]={"means":means,"difference":diff,"interval95_spatial_approx":[diff-h,diff+h] if h is not None else None,"joint_blocks":G}
    if abs(result["rail"]["difference"]-result["control"]["difference"]-result["excess"]["difference"])>1e-12:raise ValueError("Excess identity failed")
    return dict(out,status="estimated",contrasts=result)

def shared(groups):
    by={c:collections.defaultdict(list) for c in CATS}
    for c,rr in groups.items():
        for r in rr:by[c][tuple(r["block1000"])].append(r)
    a,b=(by[c] for c in CATS);keys=sorted(set(a)&set(b))
    w=np.array([min(len(a[k]),len(b[k])) for k in keys],float)
    n=int(w.sum());G=len(w);out={"blocks":G,"overlap_draw_equivalents":n}
    if n<100 or G<20:return dict(out,status="insufficient_support")
    rng=np.random.default_rng(20261201);ix=rng.integers(0,G,size=(NBOOT,G))
    wb=w[ix];den=wb.sum(axis=1)
    result={}
    for k in METRICS:
        z={}
        for i,label in enumerate(("rail","control","excess")):
            d=np.array([statistics.mean(vals(r,k)[i] for r in a[j])-statistics.mean(vals(r,k)[i] for r in b[j]) for j in keys])
            mu=float(w@d/n);sim=(wb*d[ix]).sum(axis=1)/den
            z[label]={"difference":mu,"interval95_block_bootstrap":[float(x) for x in np.quantile(sim,[.025,.975])]}
        if abs(z["rail"]["difference"]-z["control"]["difference"]-z["excess"]["difference"])>1e-12:raise ValueError("Shared excess identity failed")
        result[k]=z
    return dict(out,status="estimated",contrasts=result)

def selection(prior,rows):
    result={}
    for c in CATS:
        rr=[r for r in rows if r["status_class"]==c]
        complete={r["draw"] for r in rr if r.get("controls") is not None}
        allr=prior[c];keep=[r for r in allr if r["draw"] in complete];drop=[r for r in allr if r["draw"] not in complete]
        result[c]={}
        for label,v in (("all",allr),("retained",keep),("excluded",drop)):
            result[c][label]={"n":len(v),"blocks":len({tuple(r["block1000"]) for r in v}),"rail_means":{k:statistics.mean(metric(r["measurement"],k) for r in v) for k in METRICS} if v else None}
    return result

def main():
    p=argparse.ArgumentParser()
    for k in ("rail-dir","census","status","previous","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    previous=audit.load(a.previous);prevmeasured=audit.validate(previous)
    status=json.loads(a.status.read_text())
    if status["source_Overture_release"]!=base.SOURCE_RELEASE or not status["version"].startswith("railstatus-v1"):raise ValueError("Wrong status source")
    paths=base.validate_files(a.rail_dir,json.loads(a.census.read_text()))
    lengths,census=base.census(paths,status)
    if census!=previous["length_census"]:raise ValueError("Original census mismatch")
    rows=base.draw(paths,lengths)
    lookup={(r["status_class"],r["draw"]):r for r in previous["rows"]}
    assert len(rows)==len(lookup)==1024
    sites=[]
    for r in rows:
        c,i=r["status_class"],r["draw"];q=lookup[c,i]
        for k in ("block1000","point_state","geometry_status","whole_surface"):
            if r[k]!=q[k]:raise ValueError("Original geometry draw changed")
        if q.get("measurement") is not None:
            if r["coords"] is None:raise ValueError("Previously measured point missing")
            r["measurement"]=q["measurement"];r["site_id"]=i+(512 if c==CATS[1] else 0)
            lon,lat=r["coords"][4];sites.append({"draw":r["site_id"],"lon":lon,"lat":lat,"eligible_surface":True})
    if len(sites)!=985:raise ValueError("Wrong measured support")
    local,qa=geo.local_geometry(paths,sites)
    print(json.dumps({"local_geometry_replay":qa}),flush=True)
    counts={c:collections.Counter() for c in CATS};tiles=cover.Tiles();measured=[]
    try:
        with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR",GDAL_HTTP_TIMEOUT="45",GDAL_HTTP_MAX_RETRY="1",CPL_VSIL_CURL_ALLOWED_EXTENSIONS=".tif"):
            for i,r in enumerate(rows):
                c=r["status_class"]
                if r.get("measurement") is None:
                    counts[c]["not_original_surface_measurement"]+=1;continue
                item={k:r[k] for k in ("status_class","draw","block1000","measurement")}
                if r["site_id"] not in local:
                    item["control_status"]="geographic_window_missing"
                else:
                    pos,reason=controls(r,local[r["site_id"]])
                    if pos is None:item["control_status"]=reason
                    else:
                        try:
                            item["controls"]=[base.classify(tiles,z) for z in pos]
                            item["control_status"]="complete"
                        except Exception as e:item["control_status"]="raster_"+type(e).__name__
                counts[c][item["control_status"]]+=1;measured.append(item)
                if (i+1)%64==0:print(json.dumps({"draws":i+1,"counts":{k:dict(v) for k,v in counts.items()}}),flush=True)
    finally:tiles.close()
    sharedtiles=set(previous["tile_receipts"])&set(tiles.receipts)
    for k in sharedtiles:
        for attr in ("bytes","etag","last_modified"):
            if previous["tile_receipts"][k][attr]!=tiles.receipts[k][attr]:raise ValueError("Original shared tile metadata changed")
    groups={c:[r for r in measured if r["status_class"]==c and r.get("controls") is not None] for c in CATS}
    result={k:compare(groups,k) for k in METRICS}
    out={"version":"global-railkm-local-background-v1","source_sample_sha256":audit.SHA,"original_sample_replayed":True,
         "control_counts":{k:dict(v) for k,v in counts.items()},"local_geometry_qa":qa,"shared_source_tiles":len(sharedtiles),"tile_receipts":tiles.receipts,
         "primary":result["built_center"],"metrics":result,"shared_block":shared(groups),"selection":selection(prevmeasured,measured),
         "rows":measured,"limits":["Same original probability sample; additional endpoint, not independent confirmation",
         "Both controls screened against mapped rail only, not roads or other infrastructure",
         "500m local parallel offsets not randomly assigned reference habitats",
         "Observed 2021 cover with 2026 map flags; no operation or temporal recovery inference",
         "No causal rail effect, no direct species habitat use; complete control selection may change support"]}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,allow_nan=False))
    print(json.dumps({k:v for k,v in out.items() if k not in ("rows","tile_receipts")},allow_nan=False),flush=True)
if __name__=="__main__":main()
