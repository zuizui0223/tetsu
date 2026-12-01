#!/usr/bin/env python3
"""Independent global railway-km probability sample of surface eligibility and habitat geometry."""
import argparse, collections, hashlib, json, math, random, statistics
from pathlib import Path
import numpy as np
from pyproj import Geod, Transformer
from shapely.ops import transform
import rasterio
import analyze_paired_rail_forest_edge as old
import analyze_single_rail_forest_edge as single
import analyze_world_railstatus_local_worldcover as cover
from build_global_Overture_physical_connector_components_v361 import validate_files, SOURCE_RELEASE
from sample_entire_global_GERS_railkm_WGS84_v368b import (
    stream_source_rails,seg_m,true_WGS84_geodesic_at,original_rail_flags_at_fraction)
from aggregate_world_rail_by_status_railstatus import category,flags_of,INACTIVE_STATUS,CATEGORIES

CATS=("active_normal","inactive_normal")
N=512
SEED="tetsu-global-unconditional-railkm-habitat-20261201-v1"
BAD={"is_bridge","is_tunnel","is_covered"}
BLOCK=1000000
MIN_MEASURED=100
MIN_BLOCKS=20
METRICS=("any_edge","two_sided","one_sided","forest_available","both_forested",
         "open_center","built_center","center_tree_majority","center_built_majority")

def point_state(cat,flags):
    if flags & BAD:return "mapped_nonsurface"
    if cat=="inactive_normal" and not flags & INACTIVE_STATUS:return "inactive_flag_not_at_point"
    return "surface_candidate"

def fractions(cat,rules):
    boundaries={0.,1.}
    for rule in rules or ():
        if not isinstance(rule,dict):raise ValueError("Invalid flag rule")
        r=rule.get("between")
        if r is not None:
            if len(r)!=2:raise ValueError("Invalid flag range")
            a,b=map(float,r)
            if not 0<=a<b<=1:raise ValueError("Invalid flag range")
            boundaries.update((a,b))
    x=sorted(boundaries);out=collections.Counter()
    for a,b in zip(x,x[1:]):
        state=point_state(cat,original_rail_flags_at_fraction(rules,(a+b)/2))
        out[state]+=b-a
    if abs(sum(out.values())-1)>1e-12:raise ValueError("Length partition identity")
    return out

def whole_surface(row,cat):
    if flags_of(row)&BAD:return False
    if cat=="active_normal":return True
    return any(isinstance(f,dict) and set(f.get("values") or ())&INACTIVE_STATUS and
               (f.get("between") is None or list(f["between"])==[0,1]) for f in row.get("rail_flags") or ())

def census(paths,status):
    g=Geod(ellps="WGS84");cnt=collections.Counter();length=collections.Counter()
    split={c:collections.Counter() for c in CATS};whole=collections.Counter()
    for r in stream_source_rails(paths):
        cnt["rows"]+=1;c=category(r)
        if c not in CATEGORIES:continue
        _,L=seg_m(r,g);cnt[c]+=1;length[c]+=L
        if c in CATS:
            for k,v in fractions(c,r.get("rail_flags")).items():split[c][k]+=L*v
            if whole_surface(r,c):whole[c]+=L
    if cnt["rows"]!=2054855:raise ValueError("Incomplete railway census")
    for c in CATEGORIES:
        if cnt[c]!=status["segments"][c] or abs(length[c]/1000-status["total_km"][c])>.04:raise ValueError("Frozen source counts or km changed")
    for c in CATS:
        if abs(sum(split[c].values())-length[c])>.05:raise ValueError("Length partition mismatch")
    return length,{"rows":cnt["rows"],"counts":dict(cnt),"total_km":{k:v/1000 for k,v in length.items()},
       "point_scope_km":{c:{k:v/1000 for k,v in split[c].items()} for c in CATS},
       "whole_segment_surface_km":{c:whole[c]/1000 for c in CATS},
       "point_scope_share":{c:{k:v/length[c] for k,v in split[c].items()} for c in CATS},
       "whole_segment_surface_share":{c:whole[c]/length[c] for c in CATS}}

def coordinates(shape,xy):
    lon,lat=xy
    if abs(lat)>75 or not -180<lon<180:return None,"geographic_limit"
    f=Transformer.from_crs(4326,f"+proj=aeqd +lat_0={lat} +lon_0={lon} +datum=WGS84 +units=m +no_defs",always_xy=True)
    inv=Transformer.from_crs(f.target_crs,4326,always_xy=True)
    direction,reason=single.tangent([transform(f.transform,shape)])
    if direction is None:return None,reason
    ux,uy=direction;vx,vy=-uy,ux
    return [inv.transform(vx*b,vy*b) for b in old.CROSS],"complete"

def draw(paths,length):
    g=Geod(ellps="WGS84");eq=Transformer.from_crs(4326,6933,always_xy=True)
    targets={}
    for c in CATS:
        rng=random.Random(hashlib.sha256((SEED+"|"+c).encode()).hexdigest())
        targets[c]=sorted((rng.random()*length[c],i) for i in range(N))
    current=collections.Counter();acc=collections.Counter();rows=[];n=0
    for r in stream_source_rails(paths):
        n+=1;c=category(r)
        if c not in CATS:continue
        shape,L=seg_m(r,g);lo=acc[c];hi=lo+L
        while current[c]<N and targets[c][current[c]][0]<hi:
            t,i=targets[c][current[c]]
            if L<=0 or t<lo:raise ValueError("Invalid cumulative draw")
            f=(t-lo)/L;xy=true_WGS84_geodesic_at(shape,f,g)
            flags=original_rail_flags_at_fraction(r.get("rail_flags"),f)
            state=point_state(c,flags)
            x,y=eq.transform(*xy)
            # No coordinates leave this function except temporary internal transects.
            block=[math.floor(x/BLOCK),math.floor(y/BLOCK)] if math.isfinite(x) and math.isfinite(y) else None
            row={"status_class":c,"draw":i,"block1000":block,"point_state":state,"whole_surface":whole_surface(r,c)}
            if state=="surface_candidate":
                row["coords"],row["geometry_status"]=coordinates(shape,xy)
            else:row["coords"]=None;row["geometry_status"]="not_surface_candidate"
            rows.append(row);current[c]+=1
        acc[c]=hi
    if n!=2054855 or any(current[c]!=N or abs(acc[c]-length[c])>.05 for c in CATS):raise ValueError("Probability sample replay failed")
    if len({(r["status_class"],r["draw"]) for r in rows})!=2*N:raise ValueError("Draw IDs changed")
    return sorted(rows,key=lambda r:(r["status_class"],r["draw"]))

def classify(tiles,coords):
    v=old.read_classes(tiles,coords*3)
    if not (np.array_equal(v[0],v[1]) and np.array_equal(v[1],v[2])):raise ValueError("Duplicate reader locations changed")
    l=np.isin(v[0,:3],list(old.FOREST)).sum()>=2
    r=np.isin(v[0,6:],list(old.FOREST)).sum()>=2
    out={}
    for d,opening in (("all_open",old.OPEN),("natural_open",old.NAT_OPEN)):
        q=old.classify(v,opening)
        q["both_forested"]=float(l and r)
        q["center_tree_majority"]=float(np.isin(v[0,3:6],list(old.FOREST)).sum()>=2)
        q["center_built_majority"]=float((v[0,3:6]==50).sum()>=2)
        if abs(q["any_edge"]-q["one_sided"]-q["two_sided"])>1e-12:raise ValueError("Edge class identity")
        out[d]=q
    return out

def block_ci(groups):
    # Draw-count-weighted ratio, never equal block weighting. Spatial scores
    # are an extra dependence sensitivity for geographic generalization.
    scores=collections.Counter()
    for sign,rows,fn in groups:
        mu=statistics.mean(fn(r) for r in rows)
        for r in rows:
            if r["block1000"] is None:raise ValueError("Measured point has no block")
            scores[tuple(r["block1000"])]+=sign*(fn(r)-mu)/len(rows)
    G=len(scores)
    if G<MIN_BLOCKS:return None,G
    se=math.sqrt(G/(G-1)*sum(x*x for x in scores.values()))
    return 1.96*se,G

def estimate(rows,fn):
    if not rows:return {"n":0,"status":"no_measurement"}
    m=statistics.mean(fn(r) for r in rows)
    h,G=block_ci([(1,rows,fn)])
    out={"n":len(rows),"blocks":G,"estimate":m,"status":"estimated" if len(rows)>=MIN_MEASURED and G>=MIN_BLOCKS else "descriptive_only"}
    if h is not None:out["interval95_spatial_approx"]=[max(0,m-h),min(1,m+h)]
    return out

def summary(rows):
    result={};supported={}
    for c in CATS:
        rs=[r for r in rows if r["status_class"]==c]
        assert len(rs)==N
        es=[r for r in rs if r["point_state"]=="surface_candidate"]
        ms=[r for r in es if r.get("measurement") is not None]
        supported[c]=(es,ms)
        info={"draws":N,"point_states":dict(collections.Counter(r["point_state"] for r in rs)),
           "geometry_status":dict(collections.Counter(r["geometry_status"] for r in rs)),
           "raster_status":dict(collections.Counter(r.get("raster_status","not_attempted") for r in rs)),
           "surface_candidates":len(es),"measured":len(ms),"missing_surface":len(es)-len(ms),
           "measured_blocks":len({tuple(r["block1000"]) for r in ms}),"metrics":{}}
        for d in ("all_open","natural_open"):
            info["metrics"][d]={}
            for k in METRICS:
                f=lambda r:r["measurement"][d][k]
                val=estimate(ms,f);obs=sum(map(f,ms));missing=len(es)-len(ms)
                # No assumption about the missing eligible outcomes; finite-sample bounds.
                if es:val["surface_sample_missing_bounds"]=[obs/len(es),(obs+missing)/len(es)]
                val["joint_screen_eligible_and_metric_bounds_all_draws"]=[obs/N,(obs+missing)/N]
                info["metrics"][d][k]=val
        result[c]=info
    contrasts={}
    a,b=(supported[c][1] for c in CATS)
    for d in ("all_open","natural_open"):
        contrasts[d]={}
        for k in METRICS:
            f=lambda r:r["measurement"][d][k]
            x=result[CATS[0]]["metrics"][d][k];y=result[CATS[1]]["metrics"][d][k]
            z={"status":"insufficient_support"}
            if x["status"]==y["status"]=="estimated":
                m=x["estimate"]-y["estimate"]
                h,G=block_ci([(1,a,f),(-1,b,f)])
                if h is not None:z={"status":"estimated","estimate":m,"interval95_spatial_approx":[m-h,m+h],"blocks":G}
            for label in ("surface_sample_missing_bounds","joint_screen_eligible_and_metric_bounds_all_draws"):
                if label in x and label in y:z[label]=[x[label][0]-y[label][1],x[label][1]-y[label][0]]
            contrasts[d][k]=z
    return {"by_status":result,"active_minus_inactive":contrasts}

def selftest():
    rr=[{"between":[.2,.4],"values":["is_bridge"]},{"between":[.3,.5],"values":["is_tunnel"]}]
    a=fractions("active_normal",rr)
    assert abs(a["mapped_nonsurface"]-.3)<1e-12
    assert abs(a["surface_candidate"]-.7)<1e-12
    rr.append({"between":[.4,.8],"values":["is_disused"]})
    a=fractions("inactive_normal",rr)
    assert abs(a["surface_candidate"]-.3)<1e-12 and abs(a["inactive_flag_not_at_point"]-.4)<1e-12
    single.selftest();print("length-scope partition tests passed",flush=True)

def main():
    p=argparse.ArgumentParser()
    for k in ("rail-dir","census","status","out"):p.add_argument("--"+k,type=Path)
    p.add_argument("--self-test",action="store_true")
    a=p.parse_args();selftest()
    if a.self_test:return
    status=json.loads(a.status.read_text())
    if status["source_Overture_release"]!=SOURCE_RELEASE or not status["version"].startswith("railstatus-v1"):raise ValueError("Wrong frozen status")
    paths=validate_files(a.rail_dir,json.loads(a.census.read_text()))
    length,qa=census(paths,status);print(json.dumps({"global_length_census":qa}),flush=True)
    rows=draw(paths,length)
    print(json.dumps({"sample_geometry":{c:dict(collections.Counter(r["geometry_status"] for r in rows if r["status_class"]==c)) for c in CATS}}),flush=True)
    tiles=cover.Tiles()
    try:
        with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR",GDAL_HTTP_TIMEOUT="45",GDAL_HTTP_MAX_RETRY="1",CPL_VSIL_CURL_ALLOWED_EXTENSIONS=".tif"):
            for i,r in enumerate(rows):
                coords=r.pop("coords")
                if coords is not None:
                    try:r["measurement"]=classify(tiles,coords);r["raster_status"]="complete"
                    except Exception as e:r["raster_status"]=type(e).__name__
                if (i+1)%64==0:print(json.dumps({"draws_processed":i+1,"measured":sum(r.get("raster_status")=="complete" for r in rows)}),flush=True)
    finally:tiles.close()
    out={"version":"global-unconditional-railkm-habitat-v1","seed":SEED,"length_census":qa,"summary":summary(rows),"tile_receipts":tiles.receipts,"rows":rows,
      "limits":["Uniform independent draws with replacement from mapped segment length, not operated route-km or land area",
      "Status populations are defined by original segment flags; point-scope eligibility is not verified ground surface or actual last train",
      "2021 land-cover versus 2026 map; no causal or temporal recovery inference",
      "One transect at sampled location, no junction-wide screening, no forest-edge biological use",
      "Complete-case point estimates conditional on measurement; sample bounds address missing eligible draws, not confidence intervals",
      "Spatial score intervals approximate; no covariate matching or same-population replication of prior paired study"]}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,allow_nan=False))
    print(json.dumps({k:v for k,v in out.items() if k not in ("rows","tile_receipts")},allow_nan=False),flush=True)
if __name__=="__main__":main()
