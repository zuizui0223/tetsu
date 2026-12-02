#!/usr/bin/env python3
"""Outcome-blind local context of fixed public UKBMS survey centers."""
import argparse,collections,hashlib,json,math,random,zipfile
from pathlib import Path
import numpy as np
import pyarrow.dataset as ds
import pyarrow.fs as fs
import rasterio
from rasterio.windows import Window
from pyproj import Transformer
from shapely import wkb
from shapely.geometry import Point,box
from shapely.ops import transform
from shapely.strtree import STRtree
import audit_ukbms_rail_geometry as uk
import analyze_world_railstatus_local_worldcover as cover
from extract_entire_world_Overture_rail_parquet_v357 import inventory
from audit_global_Overture_all_rail_parquet_inventory_v356 import BUCKET,REGION
SHA="e7dc9d0b3ff7fbdb9b566f4716e2d708b7c010b555c0a8f6c594f4b17d5ef052"
SEED="tetsu-ukbms-landscape-context-20261202-v1"
N=512
RADII=(2000,5000)
ROAD=("motorway","trunk","primary","secondary","tertiary","residential","unclassified")
def load(p):
    if hashlib.sha256(p.read_bytes()).hexdigest()!=SHA:raise ValueError("Original UKBMS geometry ZIP digest changed")
    with zipfile.ZipFile(p) as z:
        n=[n for n in z.namelist() if n.rsplit("/",1)[-1]=="ukbms_rail_geometry.json"]
        if len(n)!=1:raise ValueError("Unexpected archive")
        v=json.loads(z.read(n[0]))
    if v["version"]!="ukbms-rail-geometry-support-v1" or len(v["sites"])!=900:raise ValueError("Unexpected source geometry frame")
    return v
def source_rows(old):
    p=Path("source/ukbms");p.mkdir(parents=True,exist_ok=True)
    loc,lr=uk.source("locations",p);idx,ir=uk.source("indices",p);known,tr=uk.trait_source()
    rr,qa=uk.select(loc,idx,known)
    if qa!=old["support"] or tr!=old["trait_source"]:raise ValueError("Original site-selection replay failed")
    for k,r in (("locations",lr),("indices",ir)):
        for f in ("csv_sha256","doc_sha256","rows"):
            if r[f]!=old["source_receipts"][k][f]:raise ValueError("Original UKBMS member changed")
    previous={r["ordinal"]:r for r in old["sites"]}
    if len(rr)!=900 or set(previous)!={r["ordinal"] for r in rr}:raise ValueError("Original site keys changed")
    for r in rr:
        q=previous[r["ordinal"]]
        for k,v in r.items():
            if k not in ("x","y") and v!=q[k]:raise ValueError("Original site metadata changed")
    return rr,previous
def roads(rows):
    inv=inventory()
    f=Transformer.from_crs(4326,27700,always_xy=True)
    rev=Transformer.from_crs(27700,4326,always_xy=True)
    circles=[Point(r["x"],r["y"]).buffer(5000,quad_segs=32) for r in rows]
    small=[Point(r["x"],r["y"]).buffer(2000,quad_segs=32) for r in rows]
    tree=STRtree(circles)
    # Conservative GB bounding box as in rail geometry audit.
    for g in circles:
        q=transform(rev.transform,g)
        if not box(-9.5,49,3.5,62).covers(q):raise ValueError("Site buffer outside frozen GB source bounds")
    s3=fs.S3FileSystem(anonymous=True,region=REGION)
    paths=[BUCKET+"/"+o["key"] for o in inv["all_source_parquet_objects"]]
    data=ds.dataset(paths,filesystem=s3,format="parquet")
    filt=((ds.field("subtype")=="road")&ds.field("class").isin(ROAD)&
          (ds.field(("bbox","xmin"))<=3.5)&(ds.field(("bbox","xmax"))>=-9.5)&
          (ds.field(("bbox","ymin"))<=62)&(ds.field(("bbox","ymax"))>=49))
    count=collections.Counter();seen={};tot=[{str(R):collections.Counter() for R in RADII} for _ in rows]
    cols=["id","subtype","class","geometry"]
    if len(list(data.get_fragments()))!=128:raise ValueError("Wrong inventory file count")
    for i,fragment in enumerate(data.get_fragments()):
        for batch in fragment.to_batches(schema=data.schema,columns=cols,filter=filt,batch_size=8192,batch_readahead=1,use_threads=True):
            count["bbox_rows"]+=batch.num_rows
            for row in batch.to_pylist():
                rid,c=row["id"],row["class"];raw=bytes(row["geometry"])
                if not isinstance(rid,str) or not rid or c not in ROAD or row["subtype"]!="road":raise ValueError("Unexpected road row")
                g=wkb.loads(raw)
                if g.geom_type!="LineString" or not g.is_valid or g.is_empty:raise ValueError("Invalid road line")
                # Reject bbox-only candidates outside conservative GB frame before projection.
                if not g.intersects(box(-9.5,49,3.5,62)):continue
                p=transform(f.transform,g)
                if not all(math.isfinite(v) for v in p.bounds):raise ValueError("Nonfinite road projection")
                ids=tree.query(p,predicate="intersects")
                if not len(ids):continue
                sig=hashlib.sha256(raw+c.encode()).digest()
                if rid in seen:
                    if seen[rid]!=sig:raise ValueError("Conflicting road ID")
                    count["duplicate_exact"]+=1;continue
                seen[rid]=sig;count["unique_intersecting_roads"]+=1;count[c]+=1
                for j in ids:
                    j=int(j)
                    tot[j]["5000"][c]+=p.intersection(circles[j]).length/1000
                    if p.intersects(small[j]):tot[j]["2000"][c]+=p.intersection(small[j]).length/1000
        count["files_scanned"]+=1
        if (i+1)%8==0:print(json.dumps({"road_progress":dict(count)}),flush=True)
    if count["files_scanned"]!=128:raise ValueError("Incomplete road source")
    out=[]
    for r in tot:
        q={R:{c:float(v[c]) for c in ROAD} for R,v in r.items()}
        if any(q["2000"][c]>q["5000"][c]+1e-8 for c in ROAD):raise ValueError("Road radius nesting failed")
        out.append(q)
    return out,dict(count),inv["full_object_inventory_sha256"]
def points(r,R):
    rng=random.Random(hashlib.sha256((SEED+"|"+str(r["ordinal"])).encode()).hexdigest())
    xy=[]
    for _ in range(N):
        d=R*math.sqrt(rng.random());a=2*math.pi*rng.random()
        xy.append((r["x"]+d*math.cos(a),r["y"]+d*math.sin(a)))
    return xy
def read(tiles,pts):
    groups=collections.defaultdict(list)
    for i,(x,y) in enumerate(pts):
        s,w=math.floor(y/3)*3,math.floor(x/3)*3
        key=cover.PREFIX+"ESA_WorldCover_10m_2021_v200_"+cover.tile_name(s,w)+"_Map.tif"
        groups[s,w,key].append((i,x,y))
    v=np.zeros(len(pts),dtype=np.uint8)
    for (s,w,key),rr in groups.items():
        d=tiles.open(s,w,key);ij=[(i,*d.index(x,y)) for i,x,y in rr]
        if any(not 0<=a<d.height or not 0<=b<d.width for i,a,b in ij):raise ValueError("Pixel outside original tile")
        a0=min(a for i,a,b in ij);b0=min(b for i,a,b in ij)
        data=d.read(1,window=Window(b0,a0,max(b for i,a,b in ij)-b0+1,max(a for i,a,b in ij)-a0+1))
        for i,a,b in ij:v[i]=data[a-a0,b-b0]
    return v
def habitat(tiles,r,rev,R):
    xy=points(r,R);x,y=zip(*xy);lon,lat=rev.transform(x,y)
    v=read(tiles,list(zip(lon,lat)));valid=np.isin(v,list(cover.CLASS));n=int(valid.sum())
    out={"draws":N,"valid":n,"status":"complete" if n>=.95*N else "insufficient_valid_pixels"}
    if out["status"]=="complete":
        out["fractions"]={name:float((v==k).sum()/n) for k,name in cover.CLASS.items()}
        if abs(sum(out["fractions"].values())-1)>1e-10:raise ValueError("Cover composition identity failed")
    return out
def main():
    p=argparse.ArgumentParser();p.add_argument("--previous",type=Path,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    old=load(a.previous);rows,prev=source_rows(old)
    road,counts,sha=roads(rows);print(json.dumps({"road_counts":counts}),flush=True)
    rev=Transformer.from_crs(27700,4326,always_xy=True);tiles=cover.Tiles();out=[]
    try:
        with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR",GDAL_HTTP_TIMEOUT="45",GDAL_HTTP_MAX_RETRY="1",CPL_VSIL_CURL_ALLOWED_EXTENSIONS=".tif"):
            for i,r in enumerate(rows):
                h={}
                for R in RADII:
                    try:h[str(R)]=habitat(tiles,r,rev,R)
                    except (rasterio.errors.RasterioIOError,):h[str(R)]={"status":"raster_unavailable","draws":N,"valid":0}
                out.append({**prev[r["ordinal"]],"road_km":road[i],"habitat":h})
                if (i+1)%50==0:print(json.dumps({"habitat_sites":i+1}),flush=True)
    finally:tiles.close()
    support={}
    for R in map(str,RADII):
        rr=[r for r in out if r["habitat"][R]["status"]=="complete"]
        q=uk.support(rr)
        support[R]={"complete_sites":len(rr),"missing_sites":len(out)-len(rr),
                    "missing_reasons":dict(collections.Counter(r["habitat"][R]["status"] for r in out if r["habitat"][R]["status"]!="complete")),
                    "rail_support":q,"gate":q["by_radius"][R]["passes_continuous_exposure_gate"]}
    z={"version":"ukbms-landscape-controls-v1","original_geometry_sha256":SHA,"original_sites_replayed":True,
       "road_source_inventory_sha256":sha,"road_source_counts":counts,"cover_seed":SEED,"cover_draws_per_radius":N,
       "tile_receipts":tiles.receipts,"support":support,"sites":out,"attribution":old["attribution"],
       "limits":["Approximate disk area fractions from fixed uniform points, not full raster census",
                 "Public survey center, not route location; future rail map versus observations",
                 "Mapped road km, including grade-separated road segments, not traffic",
                 "No trait outcome fitted or direction inspected; source selection fixed"]}
    uk.write(a.out,z);print(json.dumps({k:v for k,v in z.items() if k not in ("sites","tile_receipts")}),flush=True)
if __name__=="__main__":main()
