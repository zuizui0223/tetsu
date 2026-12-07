"""Sample WorldCover pixels beside the actual railway alignment on frozen HWI boundaries."""
import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from io import BytesIO
import json
from pathlib import Path
import math
import time
from zipfile import ZipFile
import zlib

import numpy as np
import pyarrow.parquet as pq
import pandas as pd
import requests
import shapely
from shapely.geometry import LineString
from shapely.ops import transform
from pyproj import CRS,Transformer
import tifffile

INV=Transformer.from_crs(6933,4326,always_xy=True)
STATIONS=np.arange(-500,501,50)
OFFSETS=np.array([-65,-35,-15,15,35,65,-365,-335,-315,315,335,365])


def crossings(work):
    with ZipFile(work/"plant_bird_bridge/bird537.zip") as z:
        frame=json.loads(z.read(z.namelist()[0]))["years"]["2023"]
    edges=[]
    for r in frame:
        (x,y),(xx,yy)=sorted((r["a"],r["b"]))
        start=((max(x,xx))*200000-17400000,(max(y,yy))*200000-7400000)
        end=(start[0]+(200000 if x==xx else 0),start[1]+(200000 if y==yy else 0))
        edges.append(LineString([INV.transform(*start),INV.transform(*end)]))
    tree=shapely.STRtree(edges)
    best={}
    files=sorted((work/"world_bird_gps/rail").glob("*/*.parquet"))
    assert len(files)==16
    for path in files:
        for batch in pq.ParquetFile(path).iter_batches(batch_size=30000,columns=["geometry","rail_flags","class","id"]):
            geom=shapely.from_wkb(batch.column("geometry").to_numpy(zero_copy_only=False))
            si,ei=tree.query(geom,predicate="crosses")
            for i,e in zip(si,ei):
                if batch.column("class")[i].as_py() not in ("standard_gauge","narrow_gauge","unknown"):
                    continue
                flags=batch.column("rail_flags")[i].as_py() or []
                # Exclude ambiguous partial-status geometries.
                if any(f.get("between") not in (None,[],[0,1]) and set(f.get("values") or []) & {"is_abandoned","is_disused","is_under_construction"} for f in flags):
                    continue
                tags={v for f in flags for v in f["values"]}
                if "is_under_construction" in tags:
                    continue
                state="inactive" if tags&{"is_abandoned","is_disused"} else "active"
                if not frame[e]["cross_"+state+"_normal"] or geom[i].geom_type!="LineString":
                    continue
                p=geom[i].intersection(edges[e])
                if p.geom_type!="Point" or geom[i].bounds[2]-geom[i].bounds[0]>180:
                    continue
                rank=(abs(edges[e].project(p,normalized=True)-.5),batch.column("id")[i].as_py())
                key=(int(e),state)
                if key in best and best[key][0]<=rank:
                    continue
                crs=CRS.from_proj4(f"+proj=aeqd +lat_0={p.y} +lon_0={p.x} +datum=WGS84 +units=m")
                fwd=Transformer.from_crs(4326,crs,always_xy=True)
                inv=Transformer.from_crs(crs,4326,always_xy=True)
                line=transform(fwd.transform,geom[i])
                t=line.project(shapely.Point(0,0))
                if min(t,line.length-t)<505:
                    continue
                ds=t+STATIONS
                xy=shapely.get_coordinates(shapely.line_interpolate_point(line,ds))
                v=shapely.get_coordinates(shapely.line_interpolate_point(line,ds+2))-shapely.get_coordinates(shapely.line_interpolate_point(line,ds-2))
                if np.linalg.norm(v,axis=1).min()<1:continue
                perp=v[:,::-1]*[-1,1]/np.linalg.norm(v,axis=1)[:,None]
                points=xy[:,None,:]+perp[:,None,:]*OFFSETS[None,:,None]
                lon,lat=inv.transform(points[:,:,0],points[:,:,1])
                best[key]=(rank,np.stack([lon,lat],axis=-1))
    return best


def ranged(url,start,end):
    for i in range(4):
        try:
            r=requests.get(url,headers={"Range":f"bytes={start}-{end}"},timeout=45)
            r.raise_for_status()
            assert r.status_code==206 and r.headers["Content-Range"].startswith(f"bytes {start}-")
            return r.content
        except (requests.RequestException,AssertionError):
            if i==3:raise
            time.sleep(i+1)


def sample(work,cache):
    cache.mkdir(exist_ok=True)
    geo=cache/"sites.npz"
    if not geo.exists():
        best=crossings(work)
        np.savez_compressed(geo,**{f"{e}_{s}":v[1] for (e,s),v in best.items()})
    with np.load(geo) as g:
        keys=sorted(g.files)
        coord=np.stack([g[k] for k in keys])
    print("geometries",len(keys),flush=True)
    values,tiles=sample_pixels(coord,cache)
    out={k:v.tolist() for k,v in zip(keys,values)}
    return dict(stations_m=STATIONS.tolist(),lateral_offsets_m=OFFSETS.tolist(),tiles=tiles,profiles=out)


def sample_pixels(coord,cache):
    lon,lat=coord.reshape(-1,2).T
    tiles=defaultdict(list)
    for i,(x,y) in enumerate(zip(lon,lat)):
        tiles[math.floor(x/3)*3,math.floor(y/3)*3].append(i)
    values=np.zeros(len(lon),dtype=np.uint8)
    def one(item):
        (x,y),ii=item
        name=f"{'N' if y>=0 else 'S'}{abs(y):02d}{'E' if x>=0 else 'W'}{abs(x):03d}"
        url=f"https://esa-worldcover.s3.eu-central-1.amazonaws.com/v200/2021/map/ESA_WorldCover_10m_2021_v200_{name}_Map.tif"
        header=cache/(name+".header")
        if not header.exists():header.write_bytes(ranged(url,0,65535))
        with tifffile.TiffFile(BytesIO(header.read_bytes())) as f:
            t=f.pages[0]
            assert t.compression==8 and t.predictor==1 and t.dtype==np.uint8
            dx,dy,_=t.tags["ModelPixelScaleTag"].value
            _,_,_,x0,y0,_=t.tags["ModelTiepointTag"].value
            h,w=t.tilelength,t.tilewidth
            ix=np.array(ii)
            row=np.floor((y0-lat[ix])/dy).astype(int)
            col=np.floor((lon[ix]-x0)/dx).astype(int)
            assert np.all((row>=0)&(row<t.imagelength)&(col>=0)&(col<t.imagewidth))
            ids=row//h*math.ceil(t.imagewidth/w)+col//w
            for idx in np.unique(ids):
                p=cache/f"{name}-{idx}.deflate"
                if not p.exists():p.write_bytes(ranged(url,t.dataoffsets[idx],t.dataoffsets[idx]+t.databytecounts[idx]-1))
                tile=np.frombuffer(zlib.decompress(p.read_bytes()),dtype=np.uint8).reshape(h,w)
                sel=ids==idx
                values[ix[sel]]=tile[row[sel]%h,col[sel]%w]
    with ThreadPoolExecutor(24) as ex:list(ex.map(one,tiles.items()))
    return values.reshape(coord.shape[:-1]),len(tiles)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("work",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    import gzip
    a.output.write_bytes(gzip.compress(json.dumps(sample(a.work,a.work/"named_rail_habitat_cache"),separators=(",",":")).encode(),mtime=0))
