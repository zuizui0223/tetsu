#!/usr/bin/env python3
"""Matched road transects on the frozen global railway-pair frame."""
import argparse, collections, hashlib, json, math, zipfile
from pathlib import Path
import numpy as np
import pyarrow.dataset as ds
import pyarrow.fs as fs
from pyproj import Transformer
from shapely import wkb
from shapely.geometry import Point
from shapely.ops import transform, unary_union, nearest_points
from shapely.strtree import STRtree
import rasterio
import analyze_single_rail_forest_edge as single
import analyze_paired_rail_forest_edge as old
import analyze_world_railstatus_local_worldcover as prior
import audit_world_railstatus_local_pair_support as geom
from extract_entire_world_Overture_rail_parquet_v357 import inventory
from audit_global_Overture_all_rail_parquet_inventory_v356 import BUCKET,REGION

OLD_SHA="dc48493c8e5c4b521e1b5ad8c376d0520364005e5acab5f67da7d2d820a7cfdc"
CLASSES=("motorway","trunk","primary","secondary","tertiary","residential","unclassified")
BAD_FLAGS={"is_bridge","is_tunnel","is_covered"}
MIN_DIST,MAX_DIST,CLEARANCE=600.,5000.,350.

def load_old(path):
    if hashlib.sha256(path.read_bytes()).hexdigest()!=OLD_SHA:raise ValueError("Rail transect artifact SHA mismatch")
    with zipfile.ZipFile(path) as z:
        names=[n for n in z.namelist() if n.rsplit("/",1)[-1]=="single_tangent_edge.json"]
        if len(names)!=1:raise ValueError("Unexpected ZIP members")
        x=json.loads(z.read(names[0]))
    if x["version"]!="paired-rail-single-transect-v2" or len(x["rows"])!=126:raise ValueError("Wrong prior frame")
    if not x["original_artifact_replay"]:raise ValueError("Unverified original rail frame")
    replay=old.evaluate(x["rows"])
    if replay["both_rail"]!=124 or replay["both_controls_each_side"]!=85:raise ValueError("Wrong prior support")
    for d,mm in replay["effects"].items():
        for m,cc in mm.items():
            for k,v in cc.items():
                q=x["result"]["effects"][d][m][k]
                if any(v[f]!=q[f] for f in ("status","pairs","blocks")):raise ValueError("Prior support mismatch")
                if v["status"]=="estimated" and max(abs(v["estimate"]-q["estimate"]),*(abs(a-b) for a,b in zip(v["interval95_approx"],q["interval95_approx"])))>1e-10:
                    raise ValueError("Prior estimate mismatch")
    return x

def road_surface(flags):
    if flags is None:return True
    if not isinstance(flags,list):raise ValueError("Unexpected road_flags")
    for flag in flags:
        if not isinstance(flag,dict) or not isinstance(flag.get("values"),list):raise ValueError("Unexpected road flag values")
        if BAD_FLAGS.intersection(flag["values"]):return False
    return True

def bbox_filter(windows):
    terms=[]
    for g in windows:
        w,s,e,n=g.bounds
        terms.append((ds.field(("bbox","xmin"))<=e)&(ds.field(("bbox","xmax"))>=w)&(ds.field(("bbox","ymin"))<=n)&(ds.field(("bbox","ymax"))>=s))
    if not terms:raise ValueError("No fixed windows")
    # balanced expression tree avoids pathological nesting.
    while len(terms)>1:
        terms=[terms[i]|terms[i+1] if i+1<len(terms) else terms[i] for i in range(0,len(terms),2)]
    return (ds.field("subtype")=="road")&ds.field("class").isin(CLASSES)&terms[0]

def extract(pairs):
    source=inventory()
    windows=[geom.window({"lon":p["inactive"][0],"lat":p["inactive"][1],"eligible_surface":True}) for p in pairs]
    if any(g is None for g in windows):raise ValueError("Original window replay failed")
    tree=STRtree(windows)
    local=collections.defaultdict(list);counts=collections.Counter();seen={}
    s3=fs.S3FileSystem(anonymous=True,region=REGION)
    # All inventory files are included. The filter is a spatial extraction,
    # not a census of all worldwide road rows.
    files=[BUCKET+"/"+x["key"] for x in source["all_source_parquet_objects"]]
    dataset=ds.dataset(files,filesystem=s3,format="parquet")
    cols=["id","subtype","class","road_flags","geometry"]
    if not set(cols+["bbox"])<=set(dataset.schema.names):raise ValueError("Missing required road fields")
    if len(list(dataset.get_fragments()))!=128:raise ValueError("Incomplete source fragments")
    filt=bbox_filter(windows)
    for i,fragment in enumerate(dataset.get_fragments()):
        for batch in fragment.to_batches(schema=dataset.schema,columns=cols,filter=filt,batch_size=8192,batch_readahead=1,use_threads=True):
            counts["bbox_rows"]+=batch.num_rows
            for r in batch.to_pylist():
                rid=r["id"];cls=r["class"]
                if not isinstance(rid,str) or not rid or cls not in CLASSES or r["subtype"]!="road":raise ValueError("Invalid source row")
                raw=bytes(r["geometry"])
                sig=hashlib.sha256(raw+json.dumps([cls,r["road_flags"]],sort_keys=True).encode()).digest()
                if rid in seen:
                    if seen[rid]!=sig:raise ValueError("Conflicting source ID")
                    counts["exact_duplicates"]+=1;continue
                seen[rid]=sig
                g=wkb.loads(raw)
                if g.is_empty or not g.is_valid or g.geom_type!="LineString":raise ValueError("Invalid road geometry")
                if g.bounds[2]-g.bounds[0]>180:counts["dateline_skipped"]+=1;continue
                idx=tree.query(g,predicate="intersects")
                if not len(idx):continue
                counts["exact_window_unique"]+=1
                if not road_surface(r["road_flags"]):counts["mapped_grade_separated"]+=1;continue
                counts["eligible_"+cls]+=1
                for j in idx:local[pairs[int(j)]["draw"]].append((rid,cls,g))
        counts["files_scanned"]+=1
        if (i+1)%8==0:print(json.dumps({"road_extraction_progress":dict(counts)}),flush=True)
    if counts["files_scanned"]!=128:raise ValueError("Incomplete source scan")
    return local,dict(counts),source["full_object_inventory_sha256"]

def projection(xy):
    lon,lat=xy
    fwd=Transformer.from_crs(4326,f"+proj=aeqd +lat_0={lat} +lon_0={lon} +datum=WGS84 +units=m +no_defs",always_xy=True)
    return fwd,Transformer.from_crs(fwd.target_crs,4326,always_xy=True)

def choose(pair,roads,rails):
    fwd,rev=projection(pair["inactive"])
    a=Point(*fwd.transform(*pair["active"]));i=Point(0,0)
    rail=unary_union([transform(fwd.transform,g) for _,g in rails])
    if rail.is_empty:raise ValueError("Missing original rail geometry")
    candidates=[]
    for rid,cls,g in roads:
        line=transform(fwd.transform,g)
        p=nearest_points(i,line)[1]
        da,di=a.distance(p),i.distance(p)
        if MIN_DIST<=da<=MAX_DIST and MIN_DIST<=di<=MAX_DIST and rail.distance(p)>=CLEARANCE:
            candidates.append((da+di,rid,cls,p,da,di))
    if not candidates:return None,"no_geometry_matched_road"
    _,rid,cls,p,da,di=min(candidates,key=lambda x:(x[0],x[1]))
    center=rev.transform(p.x,p.y)
    f,inv=projection(center)
    own=[transform(f.transform,g) for _,_,g in roads if g.distance(Point(*center))<=.0002]
    direction,reason=single.tangent(own)
    if direction is None:return None,"road_"+reason
    ux,uy=direction;vx,vy=-uy,ux
    coords=[inv.transform(vx*b,vy*b) for b in old.CROSS]
    return {"coords":coords,"road_class":cls,"distance_to_active":da,"distance_to_inactive":di},"complete"

def effects(rows):
    out={}
    for d in ("all_open","natural_open"):
        for m in ("any_edge","two_sided","one_sided","forest_flank","forest_available","open_center","built_center"):
            def f(r,s):
                return r[s]["rail"][d][m] if s!="road" else r["road"][d][m]
            targets={"active":lambda r:f(r,"active"),"inactive":lambda r:f(r,"inactive"),"road":lambda r:f(r,"road"),
                     "active_minus_road":lambda r:f(r,"active")-f(r,"road"),
                     "inactive_minus_road":lambda r:f(r,"inactive")-f(r,"road"),
                     "active_minus_inactive":lambda r:f(r,"active")-f(r,"inactive")}
            out[d+"_"+m]={k:old.summary([(tuple(r["block1000"]),fn(r)) for r in rows]) for k,fn in targets.items()}
    return out

def selftest():
    single.selftest()
    assert road_surface(None) and road_surface([{"values":["is_link"]}])
    assert not road_surface([{"values":["is_bridge"]}])
    print("road geometry source flags tests passed",flush=True)

def main():
    p=argparse.ArgumentParser()
    for k in ("rail-dir","census","status","previous","out"):p.add_argument("--"+k,type=Path)
    p.add_argument("--self-test",action="store_true")
    a=p.parse_args();selftest()
    if a.self_test:return
    previous=load_old(a.previous)
    status=json.loads(a.status.read_text())
    if status["source_Overture_release"]!=geom.SOURCE_RELEASE or not status["version"].startswith("railstatus-v1"):raise ValueError("Wrong rail source")
    paths=geom.validate_files(a.rail_dir,json.loads(a.census.read_text()))
    pairs,rails,qa=prior.frozen_points(paths,status)
    oldrows={r["draw"]:r for r in previous["rows"]}
    if len(pairs)!=126 or {r["draw"] for r in pairs}!=set(oldrows):raise ValueError("Fixed sample mismatch")
    for r in pairs:
        if [k//10 for k in r["block100"]]!=oldrows[r["draw"]]["block1000"]:raise ValueError("Fixed block mismatch")
    roads,census,source_sha=extract(pairs)
    choices=[];counts=collections.Counter()
    for p in pairs:
        q,reason=choose(p,roads[p["draw"]],rails[p["draw"]]);counts[reason]+=1
        if q is not None:choices.append((p,q))
    eligible=[(p,q) for p,q in choices if all("rail" in oldrows[p["draw"]][s] for s in ("active","inactive"))]
    blocks=len({tuple(oldrows[p["draw"]]["block1000"]) for p,q in eligible})
    print(json.dumps({"geometry_counts":dict(counts),"complete_rail_road_geometry":len(eligible),"blocks":blocks,"source_counts":census}),flush=True)
    out={"version":"matched-road-rail-edge-v1","geometry_replay":qa,"source_inventory_sha256":source_sha,"source_counts":census,
         "geometry_counts":dict(counts),"geometry_pairs":len(eligible),"geometry_blocks":blocks,"prior_replayed":True}
    rows=[];tiles=prior.Tiles()
    if len(eligible)>=old.MIN_PAIRS and blocks>=old.MIN_BLOCKS:
        try:
            with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR",GDAL_HTTP_TIMEOUT="45",GDAL_HTTP_MAX_RETRY="1",CPL_VSIL_CURL_ALLOWED_EXTENSIONS=".tif"):
                for p,q in eligible:
                    try:v=single.measure(tiles,q["coords"])
                    except Exception as e:counts["raster_"+type(e).__name__]+=1;continue
                    row=dict(oldrows[p["draw"]],road=v,road_class=q["road_class"],distance_to_active=q["distance_to_active"],distance_to_inactive=q["distance_to_inactive"])
                    rows.append(row)
        finally:tiles.close()
        common=set(previous["tile_receipts"])&set(tiles.receipts)
        for key in common:
            for attr in ("bytes","etag","last_modified"):
                if previous["tile_receipts"][key][attr]!=tiles.receipts[key][attr]:raise ValueError("Changed source tile")
        out.update(status="analyzed",effects=effects(rows),complete_triples=len(rows),complete_blocks=len({tuple(r["block1000"]) for r in rows}),shared_source_tiles=len(common),tile_receipts=tiles.receipts,road_classes=dict(collections.Counter(r["road_class"] for r in rows)),counts=dict(counts),rows=rows)
    else:out.update(status="insufficient geometry support; no new satellite reads")
    out["limits"]=["Conditional original local rail pairs, road eligibility fixed by geometry; no global road-length census",
        "Mapped flags not verified surface condition, traffic or closure history; 2021 imagery versus 2026 map",
        "One road per pair, not forest- or traffic-matched; no road-free background control",
        "No direct biological use, causal effect or recovery inference"]
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,allow_nan=False))
    print(json.dumps({k:v for k,v in out.items() if k not in ("tile_receipts","rows")},allow_nan=False),flush=True)
if __name__=="__main__":main()
