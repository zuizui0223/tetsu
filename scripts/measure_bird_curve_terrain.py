"""Sample terrain around the same mapped 5-km rail windows and link dated US traffic reports."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from io import BytesIO
from functools import lru_cache
import json,time
import numpy as np
import pandas as pd
import requests
from PIL import Image
from pyproj import Transformer
from shapely.geometry import LineString
import shapely as sh
from analyze_bird_boundary_curves import profiles,docs,work

cache=work/"curve_terrain_cache"
cache.mkdir(exist_ok=True)
def get(url,params=None):
    for i in range(4):
        try:
            r=requests.get(url,params=params,timeout=45);r.raise_for_status();return r
        except requests.RequestException:
            if i==3:raise
            time.sleep(i+1)

def geometry():
    coords=[];meta=[]
    @lru_cache(None)
    def inverse(zone):
        return Transformer.from_crs(zone,4326,always_xy=True)
    def sample(edge,status,p,xy):
        inv=inverse((32600 if p.y>=0 else 32700)+min(60,int((p.x+180)//6)+1))
        # At nine sites 500 m apart get terrain across the track and four cardinal slope probes.
        pos=np.arange(5,46,5)
        tang=xy[pos+1]-xy[pos-1];normal=tang[:,::-1]*[-1,1]/np.linalg.norm(tang,axis=1)[:,None]
        offsets=np.array([0,-1000,-500,500,1000])
        cross=xy[pos,None,:]+normal[:,None,:]*offsets[None,:,None]
        cardinal=xy[pos,None,:]+np.array([[-250,0],[250,0],[0,-250],[0,250]])
        pt=np.concatenate([cross,cardinal],axis=1)
        coords.append(np.stack(inv.transform(pt[:,:,0],pt[:,:,1]),axis=-1))
        meta.append(dict(edge=edge,state=status,zone=inv.source_crs.to_epsg(),wkb=sh.to_wkb(LineString(xy),hex=True)))
    windows=profiles(sample).query("km==5").reset_index(drop=True)
    meta=pd.DataFrame(meta)
    assert windows[['edge','state']].equals(meta[['edge','state']])
    return np.stack(coords),pd.concat([windows,meta[['zone','wkb']]],axis=1)

def terrain(coords):
    lon,lat=coords.reshape(-1,2).T;res=256*1024
    x=np.floor((lon+180)/360*res).astype(int);y=np.floor((1-np.arcsinh(np.tan(np.radians(lat)))/np.pi)/2*res).astype(int)
    tiles=pd.DataFrame({'tx':x//256,'ty':y//256}).groupby(['tx','ty']).indices
    height=np.full(len(x),np.nan)
    def sample(item):
        (a,b),idx=item;path=cache/f"dem10_{a}_{b}.png"
        if not path.exists():
            raw=get(f"https://s3.amazonaws.com/elevation-tiles-prod/terrarium/10/{a}/{b}.png").content
            img=Image.open(BytesIO(raw));img.load();path.write_bytes(raw)
        rgb=np.asarray(Image.open(path).convert('RGB'),float)[y[idx]%256,x[idx]%256]
        z=rgb[:,0]*256+rgb[:,1]+rgb[:,2]/256-32768
        height[idx]=np.where(z>-500,z,np.nan)
    with ThreadPoolExecutor(16) as pool:list(pool.map(sample,tiles.items()))
    h=height.reshape(coords.shape[:-1])
    slope=np.degrees(np.arctan(np.hypot(h[:,:,6]-h[:,:,5],h[:,:,8]-h[:,:,7])/500))
    lower=np.minimum((h[:,:,1]+h[:,:,2])/2,(h[:,:,3]+h[:,:,4])/2)-h[:,:,0]
    return pd.DataFrame(dict(slope=slope.mean(1),valley=np.where(np.isfinite(lower),lower>=20,np.nan).mean(1),valley_depth=lower.mean(1),elevation=h[:,:,0].mean(1)))

def traffic_inventory(datasets):
    cols="crossingid,latitude,longitude,revisiondate,crossingclosed,totaldaylightthrutrains,totalnighttimethrutrains"
    batches=[]
    for ds in datasets:
        offset=0
        while True:
            q={"$select":cols,"$where":"revisiondate >= '2023-01-01' AND revisiondate < '2026-01-01'","$limit":40000,"$order":"crossingid,revisiondate,:id","$offset":offset}
            dest=cache/f"{ds}_{offset}.csv"
            if not dest.exists():dest.write_bytes(get(f"https://data.transportation.gov/resource/{ds}.csv",q).content)
            d=pd.read_csv(dest,dtype={'crossingid':str});batches.append(d)
            if len(d)<40000:break
            offset+=len(d)
    d=pd.concat(batches,ignore_index=True)
    d["revisiondate"]=pd.to_datetime(d.revisiondate.str.slice(0,10))
    for col in ("longitude","latitude","totaldaylightthrutrains","totalnighttimethrutrains"):
        d[col]=pd.to_numeric(d[col],errors="coerce")
    d=d.drop_duplicates().sort_values("revisiondate")
    last=d.groupby("crossingid").revisiondate.transform("max").eq(d.revisiondate)
    d=d[last];d=d[~d.crossingid.duplicated(keep=False)]
    d=d[d.latitude.between(-90,90)&d.longitude.between(-180,180)]
    d=d[d.crossingclosed.str.lower().eq("no")].dropna()
    d=d[d.totaldaylightthrutrains.ge(0)&d.totalnighttimethrutrains.ge(0)].copy()
    d['daily']=d.totaldaylightthrutrains+d.totalnighttimethrutrains
    return d

def traffic(w,datasets=("m2f8-22s6","vhwz-raag")):
    d=traffic_inventory(datasets)
    pts=sh.points(d.longitude,d.latitude);idx=sh.STRtree(pts);matches={}
    # For each crossing, reject conflicting candidate rail lines. Exclude parallel overlapping
    # mapped windows unless they are the same aligned geometry, conservatively handled as unknown.
    for i,r in w[w.state.eq("active")].iterrows():
        line=sh.from_wkb(r.wkb);inv=Transformer.from_crs(r.zone,4326,always_xy=True)
        xmin,ymin,xmax,ymax=inv.transform_bounds(*line.buffer(35).bounds)
        q=idx.query(sh.box(xmin,ymin,xmax,ymax))
        if len(q)==0:continue
        tr=Transformer.from_crs(4326,r.zone,always_xy=True)
        dist=sh.distance(line,sh.points(*tr.transform(d.iloc[q].longitude.to_numpy(),d.iloc[q].latitude.to_numpy())))
        for j in q[dist<=25]:matches.setdefault(int(j),[]).append(i)
    result={}
    for j,candidates in matches.items():
        if len(candidates)==1:result.setdefault(candidates[0],[]).append(d.daily.iloc[j])
    if len(datasets)==2:
        (cache/"fra_link_support.json").write_text(json.dumps({"valid_inventory_crossings":len(d),"unique_assigned_crossings":sum(map(len,result.values())),"ambiguous_crossings":sum(len(v)>1 for v in matches.values()),"raw_reports":{ds:sum(len(pd.read_csv(p,usecols=["crossingid"])) for p in cache.glob(ds+"_*.csv")) for ds in datasets}}))
    return pd.Series({i:np.median(vals) for i,vals in result.items()},dtype=float)
if __name__=="__main__":
    raw=cache/'shape_samples.npz';meta=cache/'shape_windows.parquet'
    if not(raw.exists() and meta.exists()):
        coords,w=geometry();np.savez_compressed(raw,coords=coords);w.to_parquet(meta)
    else:coords=np.load(raw)["coords"];w=pd.read_parquet(meta)
    from concurrent.futures import ThreadPoolExecutor
    with ThreadPoolExecutor(2) as pool:
        ht=pool.submit(terrain,coords);ft=pool.submit(traffic,w)
        out=pd.concat([w.drop(columns=['wkb','zone']),ht.result()],axis=1)
        out.to_csv(cache/'measured.csv',index=False)
        out["daily"]=ft.result()
    out.to_csv(docs/"bird_curve_terrain_windows.csv.gz",index=False)
    print(len(out),out.isna().sum(),flush=True)
