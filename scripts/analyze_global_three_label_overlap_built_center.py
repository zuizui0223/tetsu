#!/usr/bin/env python3
"""Stage 2: exact new common-geography cohort and WorldCover built-center excess."""
import argparse,collections,hashlib,json,zipfile
from pathlib import Path
import numpy as np
import rasterio
import audit_global_three_label_overlap_sample as geom
import analyze_global_unconditional_railkm_habitat as base
import analyze_global_railkm_local_background as bg
import analyze_global_railkm_context_decomposition as prior_audit
import analyze_world_railstatus_local_worldcover as cover
from build_global_Overture_physical_connector_components_v361 import validate_files

GEOM_SHA="d996b1095e751575360abbc50e80071852073dde8faaa884eef4a8e73a46f428"
DRAW_SHA="dec444d2addc18ba582698f1f8d422e29c206c9475c49d2bddc84812d0b46bc0"
ROW_SHA="64dda551f6e3eda70a89964dc107e96558d319deddee862aab6cf4227476ca44"
FRAME_SHA="5d9818a470c5f71864296c2c8bc56234afc27afeb68ae814992b0c8e203dc683"
BG_SHA="be956af3c98be9b527c1af3001fbd17d99896c1595b081ad18c3986f775673e6"
GROUPS=geom.GROUPS
PAIRS=((0,1),(1,2),(0,2))
NBOOT=1999

def read_zip(path,sha,member):
    if hashlib.sha256(path.read_bytes()).hexdigest()!=sha:raise ValueError("Input ZIP digest mismatch: "+member)
    with zipfile.ZipFile(path) as z:
        names=[n for n in z.namelist() if n.rsplit("/",1)[-1]==member]
        if len(names)!=1:raise ValueError("Unexpected input ZIP member")
        return json.loads(z.read(names[0]))
def build_sites(paths,previous):
    if previous["version"]!="global-three-label-overlap-new-geometry-v1" or previous["status"]!="passes_geometry_only":raise ValueError("No verified geometry input")
    by,qa=geom.scan(paths);available,chosen=geom.select_blocks(by)
    if qa!=previous["population"] or len(available)!=142 or len(chosen)!=48 or geom.digest(chosen)!=FRAME_SHA or previous["chosen_block_frame_sha256"]!=FRAME_SHA:
        raise ValueError("Original population or selected block frame failed replay")
    draws=geom.sample(paths,by,chosen)
    if len(draws)!=1152 or geom.digest(draws)!=DRAW_SHA or previous["draw_cohort_sha256"]!=DRAW_SHA:raise ValueError("Exact draw digest failed replay")
    local,lqa=geom.geo.local_geometry(paths,[r for r in draws if r["coords"] is not None])
    if lqa!=previous["local_geometry_qa"]:raise ValueError("Original local geometry pass changed")
    rows=[];sites={}
    for r in draws:
        item={k:r[k] for k in ("draw","label","block1000","geometry_status")}
        if r["coords"] is None:why="no_tangent_or_geographic_support"
        elif r["draw"] not in local:why="no_local_window"
        else:
            controls,why=bg.controls(r,local[r["draw"]])
            if (controls is not None)!=(why=="complete_geometry"):raise ValueError("Inconsistent control gate")
            if controls is not None:sites[r["draw"]]=[r["coords"],*controls]
        item["control_status"]=why;rows.append(item)
    if rows!=previous["geometry_rows"] or geom.digest(rows)!=ROW_SHA or previous["geometry_cohort_sha256"]!=ROW_SHA or geom.support(rows)!=previous["support"] or len(sites)!=908:
        raise ValueError("Exact original control cohort failed replay")
    return rows,sites

def read_values(rows,sites,previous_tiles):
    tiles=cover.Tiles();result=[]
    try:
        with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR",GDAL_HTTP_TIMEOUT="45",GDAL_HTTP_MAX_RETRY="1",CPL_VSIL_CURL_ALLOWED_EXTENSIONS=".tif"):
            for i,r in enumerate(rows):
                item=dict(r)
                if r["draw"] not in sites:item["raster_status"]="not_eligible_geometry"
                else:
                    try:
                        a,b,c=[bg.metric(base.classify(tiles,x),"built_center") for x in sites[r["draw"]]]
                        v=(a,(b+c)/2,a-(b+c)/2)
                        if not all(np.isfinite(v)) or not all(0<=z<=1 for z in v[:2]):raise ValueError("invalid class fraction")
                        item.update(raster_status="complete",built_center=list(v))
                    except Exception as e:
                        item["raster_status"]="raster_error_"+type(e).__name__
                result.append(item)
                if (i+1)%64==0:
                    print(json.dumps({"draws_processed":i+1,"raster_complete":sum(x["raster_status"]=="complete" for x in result)}),flush=True)
    finally:tiles.close()
    shared=set(previous_tiles)&set(tiles.receipts)
    for k in shared:
        for attr in ("bytes","etag","last_modified"):
            if previous_tiles[k][attr]!=tiles.receipts[k][attr]:raise ValueError("Original shared WorldCover tile metadata changed")
    return result,tiles.receipts,len(shared)

def support(rows):
    by=collections.defaultdict(lambda:collections.defaultdict(list));status=collections.defaultdict(collections.Counter)
    for r in rows:
        status[r["label"]][r["raster_status"]]+=1
        if r["raster_status"]=="complete":by[tuple(r["block1000"])][r["label"]].append(r["built_center"])
    common=sorted(k for k,v in by.items() if all(v[g] for g in GROUPS))
    n=sum(min(len(by[k][g]) for g in GROUPS) for k in common)
    out={"status":"estimated" if len(common)>=geom.MIN_BLOCKS and n>=geom.MIN_EQUIV else "insufficient_imagery_support",
         "common_blocks":len(common),"overlap_draw_equivalents":n,
         "complete_draws_on_common_blocks":{g:sum(len(by[k][g]) for k in common) for g in GROUPS},
         "raster_status_by_label":{g:dict(status[g]) for g in GROUPS}}
    return by,common,out

def fit(by,common):
    # Every contrast uses identical blocks and exactly the same within-state draws.
    x=np.array([[np.mean(by[k][g],axis=0) for g in GROUPS] for k in common])
    means=x.mean(axis=0)
    if np.max(abs(means[:,0]-means[:,1]-means[:,2]))>1e-12:raise ValueError("Mean excess identity")
    n=len(x);rng=np.random.default_rng(20261201)
    ix=rng.integers(0,n,size=(NBOOT,n))
    sims=x[ix].mean(axis=1)
    m={g:{role:{"mean":float(means[j,i]),"interval95_block_bootstrap":np.quantile(sims[:,j,i],[.025,.975]).tolist()}
           for i,role in enumerate(("rail","control","excess"))} for j,g in enumerate(GROUPS)}
    result={};excess=[]
    for a,b in PAIRS:
        delta=means[a]-means[b];bs=sims[:,a,:]-sims[:,b,:]
        name=GROUPS[a]+"_minus_"+GROUPS[b]
        result[name]={role:{"difference":float(delta[i]),"interval95_block_bootstrap":np.quantile(bs[:,i],[.025,.975]).tolist()} for i,role in enumerate(("rail","control","excess"))}
        result[name]["excess"]["interval_family95_bonferroni_bootstrap"]=np.quantile(bs[:,2],[.05/6,1-.05/6]).tolist()
        excess.append(bs[:,2])
    order=list(result);diff=[result[k]["excess"]["difference"] for k in order]
    if abs(diff[0]+diff[1]-diff[2])>1e-12 or np.max(abs(excess[0]+excess[1]-excess[2]))>1e-12:raise ValueError("Three contrasts fail telescoping identity")
    return {"equal_block_means":m,"contrasts":result,"joint_excess_covariance":{"order":order,"matrix":np.cov(np.array(excess),ddof=1).tolist()},
            "n_joint_bootstrap":NBOOT}

def missing_bounds(rows):
    # Retain all geometry-eligible draws in all 48 original blocks. Only missing imagery
    # is bounded; the 244 geometry failures are outside this conditional estimand.
    by=collections.defaultdict(list)
    for r in rows:
        if r["control_status"]=="complete_geometry":by[(tuple(r["block1000"]),r["label"])].append(r)
    blocks=sorted({b for b,g in by})
    if len(blocks)!=48 or any(not by[b,g] for b in blocks for g in GROUPS):raise ValueError("Geometry-eligible common block frame changed")
    bounds={}
    for g in GROUPS:
        low=[];high=[];missing=0
        for b in blocks:
            rr=by[b,g];v=[r["built_center"][2] for r in rr if r["raster_status"]=="complete"]
            miss=len(rr)-len(v);missing+=miss
            low.append((sum(v)-miss)/len(rr));high.append((sum(v)+miss)/len(rr))
        bounds[g]={"missing_geometry_eligible":missing,"equal_48_block_mean_excess_bounds":[float(np.mean(low)),float(np.mean(high))]}
    diffs={}
    for a,b in PAIRS:
        x=bounds[GROUPS[a]]["equal_48_block_mean_excess_bounds"];y=bounds[GROUPS[b]]["equal_48_block_mean_excess_bounds"]
        diffs[GROUPS[a]+"_minus_"+GROUPS[b]]=[x[0]-y[1],x[1]-y[0]]
    return {"by_label":bounds,"pairwise_excess_bounds":diffs,"note":"Finite-sample worst-case imagery missingness bounds, not confidence intervals or recovery of geometry-excluded sites."}

def selftest():
    rows=[{"label":g,"block1000":[i,0],"raster_status":"complete","built_center":[.6-j*.2,.1,.5-j*.2]} for i in range(20) for j,g in enumerate(GROUPS) for _ in range(5)]
    by,common,s=support(rows);assert s["status"]=="estimated" and s["overlap_draw_equivalents"]==100
    f=fit(by,common);assert abs(f["contrasts"]["active_candidate_minus_abandoned"]["excess"]["difference"]-.4)<1e-12
    assert support(rows[:-1])[-1]["status"]=="insufficient_imagery_support"

def main():
    p=argparse.ArgumentParser()
    for k in ("rail-dir","census","geometry","old-sample","old-background","out"):p.add_argument("--"+k,type=Path)
    p.add_argument("--self-test",action="store_true");a=p.parse_args();selftest()
    if a.self_test:return
    previous=read_zip(a.geometry,GEOM_SHA,"global_three_label_overlap_geometry.json")
    old=prior_audit.load(a.old_sample)
    old_bg=read_zip(a.old_background,BG_SHA,"global_railkm_local_background.json")
    prev_tiles={**old["tile_receipts"],**old_bg["tile_receipts"]}
    paths=validate_files(a.rail_dir,json.loads(a.census.read_text()))
    rows,sites=build_sites(paths,previous)
    print(json.dumps({"verified_geometry_replay":True,"n_eligible":len(sites),"draw_sha":DRAW_SHA,"geometry_sha":ROW_SHA}),flush=True)
    rows,receipts,shared=read_values(rows,sites,prev_tiles)
    by,common,ss=support(rows)
    out={"version":"global-three-label-overlap-built-center-v1","geometry_zip_sha256":GEOM_SHA,"draw_sha256":DRAW_SHA,"geometry_sha256":ROW_SHA,
         "geometry_replayed":True,"geometry_support":previous["support"],"imagery_support":ss,"shared_old_tile_receipts_verified":shared,
         "tile_receipts":receipts,"missing_imagery_bounds":missing_bounds(rows),"rows":rows,
         "primary":fit(by,common) if ss["status"]=="estimated" else None,
         "limits":["New independent probability draws from the same 2026 map and 2021 imagery, not independent field data.",
                   "Target is geometry-eligible whole-label mapped segments in three-label coexistence blocks, not all rail length or actual abandoned corridors.",
                   "Equal block weighting conditional on common complete imagery, three contrasts share same support. Bootstrap intervals approximate, no causal inference.",
                   "Built-up class is not measured rail metal, disturbance intensity, species composition or ecological recovery.",
                   "Controls rail-screened only; spatial placement, map accuracy and nonrandom geometry exclusions remain. No biological outcomes."]}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,allow_nan=False,indent=2));print(json.dumps({k:v for k,v in out.items() if k not in ("rows","tile_receipts")},allow_nan=False),flush=True)
if __name__=="__main__":main()
