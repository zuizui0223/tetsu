"""Sample fixed 100-m transects. GLC_FCS30D measures earlier history; Esri 10-m measures recent transitions."""
import argparse
from collections import defaultdict,Counter
from functools import lru_cache
from concurrent.futures import ThreadPoolExecutor
import hashlib,json,math,time
import numpy as np
from pathlib import Path
import rasterio
from rasterio.windows import Window
from pyproj import Transformer
from shapely.geometry import shape
from shapely.ops import transform
from routes import CACHE,HERE,WORK

GRID=Transformer.from_crs(4326,6933,always_xy=True)
FOREST={51,52,61,62,71,72,81,82,91,92}
OPEN={10,11,12,20,120,121,122,130,140,150,152,153,200,201,202}
OTHER={181,182,183,184,185,186,187,190}

def coarse(p):
    x,y=GRID.transform(*p)
    return math.floor((x+17400000)/200000),math.floor((y+7400000)/200000)

def transects(g):
    line=shape(g["geometry"]);lon,lat=line.centroid.coords[0]
    epsg=(32600 if lat>0 else 32700)+1+int((lon+180)//6)
    tf=Transformer.from_crs(4326,epsg,always_xy=True);rev=Transformer.from_crs(epsg,4326,always_xy=True)
    line=transform(tf.transform,line)
    n=math.ceil(line.length/100);rows=[]
    for i in range(n):
        d=(i+.5)*line.length/n;m=line.interpolate(d)
        a=line.interpolate(max(0,d-20));b=line.interpolate(min(line.length,d+20))
        dx,dy=b.x-a.x,b.y-a.y;l=math.hypot(dx,dy)
        if l==0:continue
        pts=[tuple(round(v,7) for v in rev.transform(m.x-t*dy/l,m.y+t*dx/l)) for t in (0,-150,150)]
        rows.append((i,coarse(pts[0]),pts))
    counts=Counter(r[1] for r in rows)
    edges=sorted({tuple(sorted([u[1],v[1]])) for u,v in zip(rows,rows[1:]) if sum(abs(x-y) for x,y in zip(u[1],v[1]))==1})
    pair=max(edges,key=lambda e:(min(counts[c] for c in e),sum(counts[c] for c in e))) if edges else ()
    return rows,pair,counts

@lru_cache(maxsize=1)
def glc_assets():
    import pyarrow.dataset as ds
    path=WORK/"global_edge"/"glc_catalog.parquet"
    table=ds.dataset(str(path)).to_table(columns={"id":ds.field("id"),"url":ds.field("assets","data","href")})
    return dict(zip(table["id"].to_pylist(),table["url"].to_pylist()))

def address(product,p,y):
    lon,lat=p
    if product=="glc":
        left=5*math.floor(lon/5);north=5*(1+math.floor(lat/5))
        ab=lambda v,a,b:(a if v>=0 else b)+str(abs(v))
        x=ab(left,"E","W");t=ab(north,"N","S")
        tile=f"{y}-{x}{t}"
        return glc_assets()[tile]
    zone=int((lon+180)//6)+1
    band="CDEFGHJKLMNPQRSTUVWX"[min(19,int((lat+80)//8))]
    return f"https://io-10m-annual-lulc.s3.amazonaws.com/{zone:02d}{band}_{y}.tif"

def sample_job(item):
    url,pts=item
    coords=sorted(set(pts))
    digest=hashlib.sha256((url+repr(coords)).encode()).hexdigest()[:22]
    dest=CACHE/"pixels"/(digest+".npz")
    if not dest.exists():
        for attempt in range(3):
            try:
                with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR",GDAL_HTTP_TIMEOUT="50",
                                  GDAL_HTTP_MAX_RETRY="2",GDAL_CACHEMAX=48000000),rasterio.open(url) as src:
                    xs,ys=zip(*coords)
                    if not src.crs.is_geographic:
                        xs,ys=Transformer.from_crs(4326,src.crs,always_xy=True).transform(xs,ys)
                    rr,cc=rasterio.transform.rowcol(src.transform,xs,ys);bh,bw=src.block_shapes[0]
                    bins=defaultdict(list)
                    vals=np.full(len(coords),-1,dtype=np.int16)
                    for i,(r,c) in enumerate(zip(rr,cc)):
                        if 0<=r<src.height and 0<=c<src.width:bins[int(r)//bh,int(c)//bw].append((i,int(r),int(c)))
                    for (br,bc),v in bins.items():
                        top,left=br*bh,bc*bw
                        arr=src.read(1,window=Window(left,top,min(bw,src.width-left),min(bh,src.height-top)))
                        for i,r,c in v:vals[i]=arr[r-top,c-left]
                np.savez_compressed(dest,values=vals)
                break
            except Exception:
                if attempt==2:raise
                time.sleep(2)
    return url,dict(zip(coords,np.load(dest)["values"].tolist(),strict=True))

def run(key,product):
    g=json.loads((CACHE/(key+".geojson")).read_bytes())
    rows,pair,counts=transects(g)
    if pair: rows=[r for r in rows if r[1] in pair]
    stop=g["stop"]
    start=max(2000,(stop or 2002)-2) if product=="glc" else 2017
    years=list(range(start,(2022 if product=="glc" else 2024)+1))
    if product=="glc" and stop and stop<2002:
        years=sorted(set([y for y in (1985,1990,1995) if y<=stop]+years))
    jobs=defaultdict(set)
    for y in years:
        for _,_,pts in rows:
            for p in pts:jobs[address(product,p,y)].add(p)
    print(key,product,len(rows),"tiles",len(jobs),flush=True)
    with ThreadPoolExecutor(5) as ex:data=dict(ex.map(sample_job,jobs.items()))
    forest,opening,other=(FOREST,OPEN,OTHER) if product=="glc" else ({2},{5,8,11},{4,7})
    def classify(v):
        return "F" if v in forest else "O" if v in opening else "X" if v in other else "?"
    series=[["".join(classify(data[address(product,p,y)][p]) for p in pts) for y in years] for _,_,pts in rows]
    record=dict(key=key,product=product,years=years,pair=pair,cell_km={str(c):round(n*g["km"]/sum(counts.values()),3) for c,n in counts.items()},
                n=len(rows),stop=stop,positions=[[i,*c,*pts[0]] for i,c,pts in rows],classes=series,
                urls=sorted(data))
    target=CACHE/(key+"_"+product+".json")
    target.write_text(json.dumps(record,separators=(",",":")))
    print(key,product,"done",flush=True)

if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("product",choices=["glc","esri"]);ap.add_argument("routes",nargs="+");args=ap.parse_args()
    (CACHE/"pixels").mkdir(exist_ok=True)
    for key in args.routes:
        if not (CACHE/(key+"_"+args.product+".json")).exists():run(key,args.product)
