#!/usr/bin/env python3
"""Forest/open geometry on the previously frozen global paired rail sample.
Read only original ESA WorldCover classes. No outcome-driven site replacement.
"""
import argparse, json, math
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
from pyproj import Transformer
from shapely.geometry import Point, LineString
from shapely.ops import transform, unary_union
import rasterio
from rasterio.windows import Window
import analyze_world_railstatus_local_worldcover as prior
import audit_world_railstatus_local_pair_support as geom

ALONG=(-30.,0.,30.)
CROSS=(-150.,-100.,-50.,-10.,0.,10.,50.,100.,150.)
OPEN={20,30,40,50,60}
NAT_OPEN={20,30,60}
FOREST={10}
CONTROL=500.
MIN_CONTROL_CLEARANCE=100.
MIN_PAIRS=50
MIN_BLOCKS=20

def classify(v, opening=OPEN):
    v=np.asarray(v)
    if v.shape!=(3,9) or not np.isin(v,list(prior.CLASS)).all():
        raise ValueError("Missing or invalid source classes")
    left=np.isin(v[:,:3],list(FOREST)).sum(axis=1)>=2
    right=np.isin(v[:,6:],list(FOREST)).sum(axis=1)>=2
    middle=np.isin(v[:,3:6],list(opening)).sum(axis=1)>=2
    return {"any_edge":float(np.mean(middle & (left|right))),
            "two_sided":float(np.mean(middle & left & right)),
            "one_sided":float(np.mean(middle & (left^right))),
            "forest_flank":float(np.mean(np.isin(v[:,[0,1,2,6,7,8]],list(FOREST)))),
            "forest_available":float(np.mean(left|right)),
            "open_center":float(np.mean(middle)),
            "built_center":float(np.mean(v[:,3:6]==50))}

def line_parts(g):
    if g.geom_type=="LineString" and g.length>0:
        yield g
    elif hasattr(g,"geoms"):
        for p in g.geoms: yield from line_parts(p)

def layout(xy,cat,lines):
    lon,lat=xy
    fwd=Transformer.from_crs(4326,f"+proj=aeqd +lat_0={lat} +lon_0={lon} +datum=WGS84 +units=m +no_defs",always_xy=True)
    rev=Transformer.from_crs(fwd.target_crs,4326,always_xy=True)
    local=[(c,transform(fwd.transform,g)) for c,g in lines]
    allrail=unary_union([g for c,g in local])
    own=[p for c,g in local if c==cat for p in line_parts(g)]
    if not own:return None,"no_matching_line"
    origin=Point(0,0)
    line=min(own,key=lambda g:g.distance(origin))
    if line.distance(origin)>2:return None,"center_off_line"
    t=line.project(origin)
    p=line.interpolate(max(0,t-40));q=line.interpolate(min(line.length,t+40))
    dx=q.x-p.x;dy=q.y-p.y;norm=math.hypot(dx,dy)
    if norm<20:return None,"short_tangent"
    ux,uy=dx/norm,dy/norm
    vx,vy=-uy,ux
    axis=unary_union(own)
    if any(axis.distance(Point(ux*a,uy*a))>15 for a in ALONG):
        return None,"curved_or_unsupported_axis"
    def coords(offset):
        return [(ux*a+vx*(b+offset),uy*a+vy*(b+offset)) for a in ALONG for b in CROSS]
    out={}
    for name,off in (("rail",0),("control_left",-CONTROL),("control_right",CONTROL)):
        z=coords(off)
        if name!="rail":
            # Entire rectangular transect footprint, not just a center point.
            from shapely.geometry import MultiPoint
            if allrail.distance(MultiPoint(z).convex_hull)<MIN_CONTROL_CLEARANCE:continue
        out[name]=[rev.transform(x,y) for x,y in z]
    return out,"complete"

def read_classes(tiles,coords):
    groups=defaultdict(list);out=np.zeros(len(coords),dtype=np.uint8)
    for i,(x,y) in enumerate(coords):
        if not -180<=x<180 or not -90<=y<90:raise ValueError("Outside tile frame")
        south=math.floor(y/3)*3;west=math.floor(x/3)*3
        key=prior.PREFIX+"ESA_WorldCover_10m_2021_v200_"+prior.tile_name(south,west)+"_Map.tif"
        groups[(south,west,key)].append((i,x,y))
    for (south,west,key),rows in groups.items():
        ds=tiles.open(south,west,key)
        inds=[(i,*ds.index(x,y)) for i,x,y in rows]
        if any(not (0<=r<ds.height and 0<=c<ds.width) for i,r,c in inds):raise ValueError("Pixel outside source tile")
        r0=min(r for i,r,c in inds);c0=min(c for i,r,c in inds)
        arr=ds.read(1,window=Window(c0,r0,max(c for i,r,c in inds)-c0+1,max(r for i,r,c in inds)-r0+1))
        for i,r,c in inds:out[i]=arr[r-r0,c-c0]
    return out.reshape(3,9)

def summary(values):
    blocks=defaultdict(list)
    for key,val in values:blocks[key].append(val)
    n=len(values);b=len(blocks)
    if n<MIN_PAIRS or b<MIN_BLOCKS:return {"status":"insufficient_support","pairs":n,"blocks":b}
    x=np.array([np.mean(v) for v in blocks.values()])
    m=float(x.mean());s=float(x.std(ddof=1)/math.sqrt(b))
    return {"status":"estimated","pairs":n,"blocks":b,"estimate":m,"interval95_approx":[m-1.96*s,m+1.96*s]}

def evaluate(rows):
    ok=[r for r in rows if all("rail" in r[k] for k in ("active","inactive"))]
    ctrl=[r for r in ok if all(all(c in r[k] for c in ("control_left","control_right")) for k in ("active","inactive"))]
    ret={}
    for definition in ("all_open","natural_open"):
        effects={}
        for metric in ("any_edge","two_sided","one_sided","forest_flank","forest_available","open_center","built_center"):
            def v(r,k,z):return r[k][z][definition][metric]
            def c(r,k):return (v(r,k,"control_left")+v(r,k,"control_right"))/2
            contrasts={
              "active":(ok,lambda r:v(r,"active","rail")),
              "inactive":(ok,lambda r:v(r,"inactive","rail")),
              "active_minus_inactive":(ok,lambda r:v(r,"active","rail")-v(r,"inactive","rail")),
              "active_vs_nonrail":(ctrl,lambda r:v(r,"active","rail")-c(r,"active")),
              "inactive_vs_nonrail":(ctrl,lambda r:v(r,"inactive","rail")-c(r,"inactive")),
              "difference_in_spatial_contrasts":(ctrl,lambda r:v(r,"active","rail")-c(r,"active")-v(r,"inactive","rail")+c(r,"inactive"))}
            effects[metric]={k:summary([(tuple(r["block1000"]),fn(r)) for r in rr]) for k,(rr,fn) in contrasts.items()}
        ret[definition]=effects
    return {"both_rail":len(ok),"both_controls_each_side":len(ctrl),"effects":ret}

def selftest():
    r=np.tile([10,10,10,30,30,30,10,10,10],(3,1))
    assert classify(r)["any_edge"]==1 and classify(r)["two_sided"]==1
    r[:,6:]=30
    assert classify(r)["one_sided"]==1 and classify(r)["two_sided"]==0
    r[:,3:6]=50
    assert classify(r)["any_edge"]==1 and classify(r,NAT_OPEN)["any_edge"]==0
    r[:,:]=10
    assert classify(r)["any_edge"]==0
    print("synthetic geometry classifier tests passed",flush=True)

def main():
    p=argparse.ArgumentParser()
    for k in ("rail-dir","census","status","out"):p.add_argument("--"+k,type=Path)
    p.add_argument("--self-test",action="store_true")
    args=p.parse_args()
    selftest()
    if args.self_test:return
    status=json.loads(args.status.read_text())
    if status["source_Overture_release"]!=geom.SOURCE_RELEASE or not status["version"].startswith("railstatus-v1"):raise ValueError("Wrong source")
    paths=geom.validate_files(args.rail_dir,json.loads(args.census.read_text()))
    pairs,local,qa=prior.frozen_points(paths,status)
    if len(pairs)!=126:raise ValueError("Frozen pair frame did not replay")
    print(json.dumps({"geometry_replay":qa}),flush=True)
    tiles=prior.Tiles();rows=[];counts=Counter()
    try:
        with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR",GDAL_HTTP_TIMEOUT="45",GDAL_HTTP_MAX_RETRY="1",CPL_VSIL_CURL_ALLOWED_EXTENSIONS=".tif"):
            for pair in pairs:
                r={"draw":pair["draw"],"block1000":[k//10 for k in pair["block100"]]}
                for side,cat in (("active",geom.ACTIVE),("inactive",geom.INACTIVE)):
                    r[side]={}
                    positions,reason=layout(pair[side],cat,local[pair["draw"]])
                    counts[side+":"+reason]+=1
                    if positions is None:continue
                    for label,coords in positions.items():
                        try:
                            v=read_classes(tiles,coords)
                            r[side][label]={"all_open":classify(v),"natural_open":classify(v,NAT_OPEN)}
                        except Exception as e:
                            counts[side+":"+label+":"+type(e).__name__]+=1
                rows.append(r)
                if len(rows)%16==0:print(json.dumps({"progress":len(rows),"counts":dict(counts)}),flush=True)
    finally:tiles.close()
    out={"version":"paired-rail-forest-edge-v1","geometry":qa,"counts":dict(counts),"tile_receipts":tiles.receipts,"result":evaluate(rows),"rows":rows,
      "limits":["2021 land-cover versus 2026 map flags; no operation history","Conditional nearby active/inactive pairs, not globally representative rail length","three adjacent transects per site; block intervals are approximate, no pixel replication","nonrail pseudo-controls not screened against roads; no road comparison","class-level geometry proxy, not measured forest-edge use or local recovery"]}
    args.out.parent.mkdir(parents=True,exist_ok=True);args.out.write_text(json.dumps(out,allow_nan=False))
    print(json.dumps({"result":out["result"],"counts":out["counts"]},allow_nan=False),flush=True)
if __name__=="__main__":main()
