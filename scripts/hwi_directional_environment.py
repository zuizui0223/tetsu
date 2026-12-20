"""Measure independent environmental orientation at fixed boundary sites and rail crossings.
DEM Terrarium z10; WorldCover 2021 categorical overview (roughly 80–320m).
Geodesic equal-length normal/tangent pairs; no outcomes used for sampling."""
import json,math,time
from pathlib import Path
from zipfile import ZipFile
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from io import BytesIO
import numpy as np,pandas as pd,requests,rasterio
from PIL import Image
from pyproj import Transformer,Geod
GEOD=Geod(ellps='WGS84')
INV=Transformer.from_crs(6933,4326,always_xy=True)
def key(r):return tuple(sorted(map(tuple,r)))
def make_sites():
    with ZipFile('github-actions-artifact-15469412617.zip') as z:
        frame=json.loads(z.read('frozen_hwi_537_frame.json'))['years']['2023']
    sites=[]
    for row in frame:
        a,b=key([row['a'],row['b']])
        horizontal=a[1]==b[1]
        x=max(a[0],b[0])*200000-17400000;y=max(a[1],b[1])*200000-7400000
        for f in np.arange(.1,1,.1):
            lon,lat=INV.transform(x+200000*f*(not horizontal),y+200000*f*horizontal)
            for lag in (5,20):
                sites.append(dict(edge=[a,b],state='background',km=lag,lon=lon,lat=lat))
    rail=json.loads(Path('rail_environment_crossings.json').read_text())
    for r in rail:sites.append(dict(edge=r['key'],state=r['state'],km=r['km'],lon=r['lon'],lat=r['lat']))
    coord=[]
    for r in sites:
        # horizontal neighbor connection is E–W, vertical is N–S.
        normal=90 if r['edge'][0][1]==r['edge'][1][1] else 0
        az=np.array([normal,normal+180,normal+90,normal+270])
        lon,lat,_=GEOD.fwd(np.repeat(r['lon'],4),np.repeat(r['lat'],4),az,np.repeat(r['km']*500.,4))
        coord.append(np.column_stack([lon,lat]))
    return sites,np.array(coord)
def retry_fetch(url):
    for k in range(4):
        try:
            r=requests.get(url,timeout=50)
            if r.status_code==404:return None
            r.raise_for_status();return r.content
        except requests.RequestException:
            if k==3:raise
            time.sleep(k+1)
def sample_dem(xy):
    lon,lat=xy.reshape(-1,2).T
    ok=np.isfinite(lon)&np.isfinite(lat)&(abs(lat)<85.)
    n=256*1024
    x=np.floor((lon[ok]+180)/360*n).astype(int)%n
    y=np.floor((1-np.arcsinh(np.tan(np.radians(lat[ok])))/np.pi)/2*n).astype(int)
    idx=np.flatnonzero(ok)
    groups=defaultdict(list)
    for i,a,b in zip(idx,x,y):groups[(a//256,b//256)].append((i,a%256,b%256))
    out=np.full(len(lon),np.nan)
    def one(it):
        (a,b),pts=it
        raw=retry_fetch(f'https://s3.amazonaws.com/elevation-tiles-prod/terrarium/10/{a}/{b}.png')
        if raw is None:return
        ar=np.asarray(Image.open(BytesIO(raw)).convert('RGB'),float)
        i,x,y=np.array(pts).T
        h=ar[y,x,0]*256+ar[y,x,1]+ar[y,x,2]/256-32768
        out[i]=np.where((h>-500)&(h<9000),h,np.nan)
    with ThreadPoolExecutor(24) as pool:list(pool.map(one,groups.items()))
    print('DEM tiles',len(groups),'valid',int(np.isfinite(out).sum()),flush=True)
    return out.reshape(xy.shape[:-1])
def sample_veg(xy):
    lon,lat=xy.reshape(-1,2).T
    groups=defaultdict(list)
    for i,(x,y) in enumerate(zip(lon,lat)):
        if np.isfinite(x+y) and abs(y)<84:groups[math.floor(x/3)*3,math.floor(y/3)*3].append(i)
    out=np.zeros(len(lon),np.uint8);receipt={}
    def one(it):
        (x,y),ii=it
        name=f"{'N' if y>=0 else 'S'}{abs(y):02d}{'E' if x>=0 else 'W'}{abs(x):03d}"
        url=f'https://esa-worldcover.s3.eu-central-1.amazonaws.com/v200/2021/map/ESA_WorldCover_10m_2021_v200_{name}_Map.tif'
        h=requests.head(url,timeout=40)
        if h.status_code in (403,404):
            receipt[name]={'status':'unavailable','http':h.status_code};return
        h.raise_for_status()
        for attempt in range(4):
            try:
                with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN='EMPTY_DIR',CPL_VSIL_CURL_ALLOWED_EXTENSIONS='.tif',GDAL_HTTP_MAX_RETRY=3,GDAL_HTTP_RETRY_DELAY=1):
                    uri='/vsicurl/'+url
                    with rasterio.open(uri) as ds:
                        ovs=ds.overviews(1)
                        if not ovs:raise ValueError('No overviews on '+name)
                        level=min(range(len(ovs)),key=lambda j:abs(np.log(ovs[j]/16)))
                        factor=ovs[level]
                    with rasterio.open(uri,OVERVIEW_LEVEL=str(level)) as ds:
                        assert max(ds.width,ds.height)<10000,(name,ds.shape)
                        a=ds.read(1)
                        row,col=rasterio.transform.rowcol(ds.transform,lon[ii],lat[ii])
                        row=np.asarray(row);col=np.asarray(col)
                        valid=(row>=0)&(row<ds.height)&(col>=0)&(col<ds.width)
                        out[np.asarray(ii)[valid]]=a[row[valid],col[valid]]
                        receipt[name]={'status':'ok','factor':factor,'etag':h.headers.get('ETag')}
                return
            except (rasterio.errors.RasterioError,OSError):
                if attempt==3:raise
                time.sleep(attempt+1)
    with ThreadPoolExecutor(12) as pool:list(pool.map(one,groups.items()))
    print('WorldCover tiles',len(groups),'valid',int((out>0).sum()),flush=True)
    Path('direction_env_tile_receipt.json').write_text(json.dumps(receipt))
    return out.reshape(xy.shape[:-1])
def aggregate(sites,h,v):
    # Use a site only if BOTH orientations have valid terrestrial land-cover
    # and elevation endpoints. Water is not a terrestrial continuity proxy.
    good=np.isfinite(h).all(axis=1)&np.isin(v,[10,20,30,40,50,60,70,90,95,100]).all(axis=1)
    # Absolute elevation differences per km; normal-vs-tangent contrast.
    a=np.abs(h[:,0]-h[:,1]);b=np.abs(h[:,2]-h[:,3])
    metrics={'terrain_normal':a,'terrain_tangent':b,'cover_normal':(v[:,0]!=v[:,1]).astype(float),'cover_tangent':(v[:,2]!=v[:,3]).astype(float)}
    for label,classes in [('wood',[10,95]),('lowveg',[20,30,90,100])]:
        m=np.isin(v,classes)
        metrics[label+'_normal']=(m[:,0]&m[:,1]).astype(float)
        metrics[label+'_tangent']=(m[:,2]&m[:,3]).astype(float)
    d=pd.DataFrame(sites);d.edge=d.edge.map(key);d['valid']=good
    for k,a in metrics.items():d[k]=np.where(good,a/d.km.to_numpy() if k.startswith('terrain') else a,np.nan)
    out=[]
    for (e,state,km),g in d.groupby(['edge','state','km']):
        n=int(g.valid.sum());tot=len(g)
        # At least 5/9 independent anchors; at actual rail crossings require
        # at least one and at least half of all mapped crossings.
        qualifies=n>=5 if state=='background' else n>=max(1,math.ceil(tot/2))
        r=dict(edge=e,state=state,km=int(km),valid=n,total=tot,eligible=bool(qualifies))
        if qualifies:
            for k in metrics:r[k]=float(g[k].mean())
        out.append(r)
    return out
if __name__=='__main__':
    sites,xy=make_sites()
    print('sites',len(sites),'points',xy.size//2,flush=True)
    with ThreadPoolExecutor(2) as pool:
        h=pool.submit(sample_dem,xy);v=pool.submit(sample_veg,xy)
        h=h.result();v=v.result()
    out=aggregate(sites,h,v)
    Path('direction_environment.json').write_text(json.dumps(out,allow_nan=False))
    np.savez_compressed('direction_env_samples.npz',coords=xy,height=h,cover=v)
    print(pd.DataFrame(out).groupby(['state','km']).eligible.agg(['size','sum']),flush=True)
