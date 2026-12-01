#!/usr/bin/env python3
"""Point-scoped crossing eligibility on the original 537 HWI boundary frame."""
import argparse, collections, hashlib, json, math
from pathlib import Path
import numpy as np
from pyproj import Transformer, Geod
from shapely.ops import transform
import rasterio
import aggregate_world_rail_boundary_crossings as bc
import audit_world_railstatus_local_pair_support as geo
import analyze_single_rail_forest_edge as single
import analyze_paired_rail_forest_edge as edge
import analyze_world_railstatus_local_worldcover as cover
from aggregate_world_rail_by_status_railstatus import category,flags_of,INACTIVE_STATUS
from sample_entire_global_GERS_railkm_WGS84_v368b import stream_source_rails, original_rail_flags_at_fraction
from shapely import wkb
from analyze_global_unconditional_railkm_habitat import point_state

W=200000
CATS=("active_normal","inactive_normal")
MAX_SAMPLES=3
BAD={"is_bridge","is_tunnel","is_covered"}
SEED="tetsu-hwi-crossing-geometry-20261201-v1"
def key(a,b):
    return tuple(sorted((tuple(a),tuple(b))))
def located_crossings(points):
    # Exact original interior traversal with transition coordinates.
    prev=None;out=collections.defaultdict(list)
    for jseg,((x0,y0),(x1,y1)) in enumerate(zip(points,points[1:])):
        dx=x1-x0;dy=y1-y0
        if dx==0 and dy==0:continue
        if ((dx==0 and abs((x0-bc.X_START)/W-round((x0-bc.X_START)/W))<1e-10) or
            (dy==0 and abs((y0-bc.Y_START)/W-round((y0-bc.Y_START)/W))<1e-10)):
            prev=None;continue
        ts=[0.,1.]
        for a,b,d,start in ((x0,x1,dx,bc.X_START),(y0,y1,dy,bc.Y_START)):
            if d==0:continue
            low,high=sorted((a,b))
            for j in range(math.floor((low-start)/W)+1,math.ceil((high-start)/W)):
                t=(start+j*W-a)/d
                if 1e-12<t<1-1e-12:ts.append(t)
        ts=sorted(set(ts))
        for a,b in zip(ts,ts[1:]):
            if b-a<=1e-12:continue
            m=(a+b)/2;cur=bc.tile(x0+m*dx,y0+m*dy,W)
            if prev is not None and cur is not None and cur!=prev:
                if abs(cur[0]-prev[0])+abs(cur[1]-prev[1])==1:
                    out[key(prev,cur)].append(((x0+a*dx,y0+a*dy),jseg,a))
            prev=cur
    return out
def surface(row,cat):
    if flags_of(row)&BAD:return False
    if cat=="inactive_normal":
        return any(isinstance(f,dict) and set(f.get("values") or ())&INACTIVE_STATUS and
                   (f.get("between") is None or list(f["between"])==[0,1]) for f in row.get("rail_flags") or ())
    return True
GEO=Geod(ellps="WGS84")
FLAG_MARGIN=2.0
def point_fraction(hit,vertices,inverse):
    point,j,_=hit
    lon,lat=inverse.transform(*point)
    if not all(map(math.isfinite,(lon,lat))):return None,"invalid_crossing_location"
    lengths=[];azs=[]
    for a,b in zip(vertices,vertices[1:]):
        az,_,L=GEO.inv(*a,*b);lengths.append(abs(L));azs.append(az)
    total=sum(lengths)
    if total<=0 or lengths[j]<=0:return None,"invalid_crossing_location"
    a=vertices[j];_,_,d=GEO.inv(*a,lon,lat)
    if d>lengths[j]+FLAG_MARGIN:return None,"crossing_geodesic_mismatch"
    d=min(lengths[j],max(0.,d))
    x,y,_=GEO.fwd(*a,azs[j],d)
    if abs(GEO.inv(x,y,lon,lat)[2])>FLAG_MARGIN:return None,"crossing_geodesic_mismatch"
    return ((sum(lengths[:j])+d)/total,total),"complete"

def scope_eligibility(cat,rules,f,L):
    # Conservative fixed +/-2 m along the original geodesic length, including
    # every flag subinterval intersecting that window. No status reassignment.
    low=max(0.,f-FLAG_MARGIN/L);high=min(1.,f+FLAG_MARGIN/L)
    endpoints={low,high,f}
    for rule in rules or ():
        rng=rule.get("between")
        if rng is not None:
            a,b=map(float,rng)
            if not 0<=a<b<=1:raise ValueError("Bad flag scope")
            for x in (a,b):
                if low<x<high:endpoints.add(x)
    z=sorted(endpoints)
    states={point_state(cat,original_rail_flags_at_fraction(rules,x)) for x in z}
    states.update(point_state(cat,original_rail_flags_at_fraction(rules,(a+b)/2)) for a,b in zip(z,z[1:]))
    if states=={"surface_candidate"}:return "complete"
    if len(states)>1:return "flag_boundary_ambiguous"
    return next(iter(states))

def transect(point,geom,inverse):
    lon,lat=inverse.transform(*point)
    if abs(lat)>75 or not -180<lon<180:return None,"geographic_limit"
    f=Transformer.from_crs(4326,f"+proj=aeqd +lat_0={lat} +lon_0={lon} +datum=WGS84 +units=m +no_defs",always_xy=True)
    inv=Transformer.from_crs(f.target_crs,4326,always_xy=True)
    q=transform(f.transform,geom)
    direction,status=single.tangent([q])
    if direction is None:return None,status
    ux,uy=direction;vx,vy=-uy,ux
    return [inv.transform(vx*b,vy*b) for b in edge.CROSS],"complete"
def scan(paths,targets,expected,prior_rows):
    f=Transformer.from_crs(4326,6933,always_xy=True);inv=Transformer.from_crs(6933,4326,always_xy=True)
    counts=collections.Counter();eligible=collections.Counter();samples=collections.defaultdict(list)
    previous_surface=collections.Counter();reasons=collections.defaultdict(collections.Counter)
    n=0
    for row in stream_source_rails(paths):
        n+=1;c=category(row)
        if c not in CATS:continue
        g=wkb.loads(bytes(row["geometry"]))
        if g.is_empty or g.geom_type!="LineString":raise ValueError("Invalid rail source geometry")
        lon,lat=zip(*[(p[0],p[1]) for p in g.coords])
        if max(lon)-min(lon)>180:continue
        x,y=f.transform(lon,lat)
        if not all(map(math.isfinite,(*x,*y))):continue
        aa,bb=bc.tile(min(x),min(y),W),bc.tile(max(x),max(y),W)
        if aa==bb and aa is not None:continue
        pts=list(zip(x,y))
        cr=located_crossings(pts)
        if set(cr)!=bc.crossing_edges(pts,W):raise ValueError("Original crossing traversal mismatch")
        for k,positions in cr.items():
            if k not in targets:continue
            u=(k,c);counts[u]+=1
            if surface(row,c):previous_surface[u]+=1
            hit=min(positions)  # same first crossing point as prior, not chosen by eligibility
            fraction,reason=point_fraction(hit,list(zip(lon,lat)),inv)
            if fraction is not None:reason=scope_eligibility(c,row.get("rail_flags"),*fraction)
            reasons[u][reason]+=1
            if reason!="complete":continue
            eligible[u]+=1
            rank=hashlib.sha256((SEED+"|"+str(k)+"|"+c+"|"+row["id"]).encode()).hexdigest()
            cand=(rank,hit[0],g)
            v=samples[u]
            v.append(cand);v.sort(key=lambda z:z[0])
            if len(v)>MAX_SAMPLES:v.pop()
        if n%250000==0:print(json.dumps({"rows_seen":n,"target_crossings":sum(counts.values())}),flush=True)
    if n!=2054855:raise ValueError("Incomplete original rail census")
    if any(counts[k,c]!=expected[k,c] for k in targets for c in CATS):raise ValueError("Frozen crossing counts mismatch")
    out={}
    for k in sorted(targets):
        out[k]={}
        for c in CATS:
            u=(k,c);selected=samples[u]
            if previous_surface[u]!=prior_rows[k]["status"][c]["n_surface_eligible"]:raise ValueError("Old whole-segment eligibility count mismatch")
            if counts[u]!=sum(reasons[u].values()):raise ValueError("Point eligibility denominator mismatch")
            assert len(selected)==min(MAX_SAMPLES,eligible[u])
            coords=[];qa=collections.Counter()
            for _,p,g in selected:
                z,s=transect(p,g,inv);qa[s]+=1
                if z is not None:coords.append(z)
            out[k][c]={"n_crossing":counts[u],"n_surface_eligible":eligible[u],
                         "n_selected":len(selected),"geometry_status":dict(qa),"coords":coords,
                         "original_whole_surface":previous_surface[u],"point_scope_reasons":dict(reasons[u]),
                         "complete_geometry":counts[u]==0 or (len(selected)>0 and len(coords)==len(selected))}
    return out
def support(data,targets,phase):
    field="complete_"+phase
    keys=[k for k,v in data.items() if all(v[c].get(field,False) for c in CATS)]
    blocks=collections.defaultdict(set)
    for k in keys:blocks[targets[k]].add(int(data[k]["active_normal"]["n_crossing"]>0))
    return {"complete_boundaries":len(keys),"blocks":len(blocks),"active_varying_blocks":sum(len(v)>1 for v in blocks.values()),
             "complete_positive_crossing":{c:sum(v[c]["n_crossing"]>0 and v[c].get(field,False) for v in data.values()) for c in CATS},
             "positive_crossing":{c:sum(v[c]["n_crossing"]>0 for v in data.values()) for c in CATS}}
def selftest():
    x=bc.X_START+20*W;y=bc.Y_START+20.5*W
    a=[(x-50,y),(x+50,y)]
    c=located_crossings(a);assert set(c)==bc.crossing_edges(a,W) and list(c.values())[0][0][0]==(x,y)
    a=[(x-50,y),(x,y),(x+50,y)]
    assert set(located_crossings(a))==set(c)
    assert not located_crossings([(x,y-50),(x,y+50)])
    rules=[{"between":[.2,.4],"values":["is_bridge"]}]
    assert scope_eligibility("active_normal",rules,.6,100)=="complete"
    assert scope_eligibility("active_normal",rules,.3,100)=="mapped_nonsurface"
    assert scope_eligibility("active_normal",rules,.4,100)=="flag_boundary_ambiguous"
    single.selftest()
def main():
    p=argparse.ArgumentParser()
    for k in ("rail-dir","census","frame","crossings","old-geometry","out"):p.add_argument("--"+k,type=Path)
    p.add_argument("--self-test",action="store_true")
    a=p.parse_args();selftest()
    if a.self_test:return
    frame=json.loads(a.frame.read_text())
    if frame["version"]!="frozen-hwi-537-model-frame-v1" or frame["n"]!=537:raise ValueError("Original frame missing")
    targets={key(r["a"],r["b"]):(r["continent"],tuple(r["block"])) for r in frame["years"]["2025"]}
    if len(targets)!=537 or len(set(targets.values()))!=72:raise ValueError("Original block support mismatch")
    for year,rows in frame["years"].items():
        if {key(r["a"],r["b"]):(r["continent"],tuple(r["block"])) for r in rows}!=targets:raise ValueError("Original year frame mismatch")
    prior=json.loads(a.crossings.read_text())
    if prior["version"]!="railstatus-direct-grid-boundary-v1" or not prior["source_verified"] or prior["release"]!=geo.SOURCE_RELEASE:raise ValueError("Wrong crossing aggregate")
    expected=collections.Counter()
    for c in CATS:
        for r in prior["edges"][str(W)][c]:
            k=key(r["a"],r["b"])
            if k in targets:expected[k,c]=r["crossing_source_segments"]
    old_geo=json.loads(a.old_geometry.read_text())
    if old_geo["version"]!="macro-hwi-crossing-edge-feasibility-v1" or old_geo["geometry_support"]["complete_boundaries"]!=283 or old_geo["geometry_support"]["active_varying_blocks"]!=18:raise ValueError("Wrong prior geometry")
    previous={key(r["a"],r["b"]):r for r in old_geo["rows"]}
    if set(previous)!=set(targets):raise ValueError("Previous pair keys changed")
    paths=geo.validate_files(a.rail_dir,json.loads(a.census.read_text()))
    data=scan(paths,targets,expected,previous)
    pre=support(data,targets,"geometry");print(json.dumps({"geometry_support":pre}),flush=True)
    tiles=cover.Tiles()
    if pre["complete_boundaries"]>=100 and pre["active_varying_blocks"]>=20:
        try:
            with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR",GDAL_HTTP_TIMEOUT="45",GDAL_HTTP_MAX_RETRY="1",CPL_VSIL_CURL_ALLOWED_EXTENSIONS=".tif"):
                for j,(k,row) in enumerate(data.items()):
                    for c,v in row.items():
                        m=[];qa=collections.Counter()
                        if v["complete_geometry"]:
                            for coords in v["coords"]:
                                try:m.append(single.measure(tiles,coords));qa["complete"]+=1
                                except Exception as e:qa[type(e).__name__]+=1
                        v["raster_status"]=dict(qa)
                        v["complete_raster"]=v["n_crossing"]==0 or (v["complete_geometry"] and len(m)==v["n_selected"])
                        # No crossing is zero exposure; missing geometry is null.
                        v["measurement"]=({d:{k:float(np.mean([x[d][k] for x in m])) for k in m[0][d]} for d in m[0]} if m and v["complete_raster"] else None)
                    if (j+1)%25==0:print(json.dumps({"measured_boundaries":j+1}),flush=True)
        finally:tiles.close()
        post=support(data,targets,"raster");status="measured" if post["complete_boundaries"]>=100 and post["active_varying_blocks"]>=20 else "insufficient raster support"
    else:post=None;status="insufficient geometry support; no imagery read"
    rows=[]
    for k,v in data.items():
        for c in CATS:v[c].pop("coords")
        rows.append({"a":k[0],"b":k[1],"status":v})
    out={"version":"macro-hwi-point-scoped-crossing-edge-v2","status":status,"geometry_support":pre,"raster_support":post,
         "tile_receipts":tiles.receipts,"rows":rows,"limits":["Crossing-segment sample, not whole railway corridor or independent bird observations",
         "Missing positive crossings not treated as absence; no road or biological causal test",
         "Up to three point-scope surface candidates per status; +/-2m scope margin; 2021 satellite vs 2026 map"]}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,allow_nan=False))
    print(json.dumps({k:v for k,v in out.items() if k not in ("rows","tile_receipts")},allow_nan=False),flush=True)
if __name__=="__main__":main()
