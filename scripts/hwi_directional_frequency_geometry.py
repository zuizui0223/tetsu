"""Actual crossing chord alignment with geographical grid-neighbor direction."""
from functools import lru_cache
from pathlib import Path
from zipfile import ZipFile
import json
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from pyproj import Transformer,Geod
import shapely as sh
GEOD=Geod(ellps='WGS84')
work=Path('source')
with ZipFile(work/'plant_bird_bridge/bird537.zip') as z:
    rows=json.loads(z.read('frozen_hwi_537_frame.json'))['years']['2023']
key=lambda r:tuple(sorted((tuple(r["a"]),tuple(r["b"]))))
@lru_cache(None)
def inverse(zone,north):
    return Transformer.from_crs((32600 if north else 32700)+zone,4326,always_xy=True).transform
@lru_cache(None)
def project(zone,north):
    return Transformer.from_crs(4326,(32600 if north else 32700)+zone,always_xy=True).transform

def profiles():
    inv=Transformer.from_crs(6933,4326,always_xy=True)
    edges=[]
    for row in rows:
        a,b=key(row);x=max(a[0],b[0])*200000-17400000;y=max(a[1],b[1])*200000-7400000
        edges.append(sh.LineString([inv.transform(x,y),inv.transform(x+200000*(a[0]==b[0]),y+200000*(a[1]==b[1]))]))
    tree=sh.STRtree(edges);found=[]
    paths=sorted((work/"world_bird_gps/rail").glob("*/*.parquet"));assert len(paths)==16
    for path in paths:
        for batch in pq.ParquetFile(path).iter_batches(batch_size=40000,columns=["id","geometry","rail_flags","class"]):
            geom=sh.from_wkb(batch.column("geometry").to_numpy(zero_copy_only=False))
            ids,eids=tree.query(geom,predicate="crosses")
            for j,e in zip(ids,eids):
                r=rows[e];line=geom[j]
                if line.geom_type!="LineString" or line.bounds[2]-line.bounds[0]>180 or batch.column("class")[j].as_py() not in ("standard_gauge","narrow_gauge","unknown"):continue
                flags=batch.column("rail_flags")[j].as_py() or []
                if any("is_under_construction" in f["values"] or (f.get("between") not in (None,[],[0,1]) and set(f["values"])&{"is_abandoned","is_disused"}) for f in flags):continue
                status="inactive" if any(set(f["values"])&{"is_abandoned","is_disused"} for f in flags) else "active"
                if not r["cross_"+status+"_normal"]:continue
                for p in sh.get_parts(line.intersection(edges[e])):
                    if p.geom_type!="Point":continue
                    proj=project(min(60,int((p.x+180)//6)+1),p.y>=0)
                    g=sh.transform(line,proj,interleaved=False);at=g.project(sh.Point(*proj(p.x,p.y)))
                    for km in (1,5):
                        half=500*km
                        if min(at,g.length-at)<half:continue
                        coords=sh.get_coordinates(sh.line_interpolate_point(g,at+np.arange(-half,half+1,100)))
                        lon,lat=inverse(min(60,int((p.x+180)//6)+1),p.y>=0)(*coords[[0,-1]].T)
                        az,_,dist=GEOD.inv(lon[0],lat[0],lon[1],lat[1])
                        if dist<100:continue
                        horizontal=key(r)[0][1]==key(r)[1][1]
                        align=float(np.sin(np.deg2rad(az))**2 if horizontal else np.cos(np.deg2rad(az))**2)
                        found.append((int(e),status,km,align))
    return pd.DataFrame(found,columns=["edge","state","km","align"])


if __name__=='__main__':
    data=profiles()
    out=[]
    for (i,s,k),g in data.groupby(['edge','state','km']):
        out.append(dict(edge=key(rows[i]),state=s,km=int(k),n=len(g),alignment=float(g['align'].mean()),median=float(g['align'].median())))
    Path('geometry_alignment.json').write_text(json.dumps(out))
    print(data.groupby(['state','km']).size())
