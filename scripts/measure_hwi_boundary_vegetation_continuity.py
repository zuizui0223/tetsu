#!/usr/bin/env python3
"""Outcome-blind mapped vegetation patch continuity on frozen HWI cell edges.

Separate habitat connectivity from source connector-component reach. At nine
fixed fractions of each shared 200-km projected boundary, use a 1-km square
on a 10-m local AEQD grid. Measure woody and low-natural-vegetation cover and
area in four-neighbour patches touching the two opposing faces across the
boundary. These are local raster proxies, not rail-aligned flight corridors
or complete coverage of the 200-km shared edge.
"""
import argparse,collections,hashlib,json,math,pathlib,sys,zipfile
import numpy as np
from scipy.ndimage import label
from pyproj import Transformer
from affine import Affine
from rasterio.windows import from_bounds,Window
from rasterio.warp import reproject,Resampling,transform_bounds
FRAME_SHA='808f304ca21276b6c0f76d8ee4ed802d68a7b2088f7e099c8ff72e0f5f5b5f6f'
REACH_SHA='2cfa675e1a5038d369210ff7d12563e09ddfa0f471394e16c73e9e28cc908f98'
CATS=('active_normal','inactive_normal')
MASKS={'woody':(10,95),'low_natural_vegetation':(20,30)}
CLASSES=(10,20,30,40,50,60,70,80,90,95,100)
ORIGIN=(-17400000,-7400000);W=200000
SIZE=100;PX=10;HALF=500
FRACTIONS=tuple(i/10 for i in range(1,10))
NEIGH=np.array([[0,1,0],[1,1,1],[0,1,0]],dtype=np.uint8)
FWD=Transformer.from_crs(4326,6933,always_xy=True)
INV=Transformer.from_crs(6933,4326,always_xy=True)
DST=Affine(PX,0,-HALF,0,-PX,HALF)
def load(p,sha,member):
    if hashlib.sha256(p.read_bytes()).hexdigest()!=sha:raise ValueError('Source ZIP SHA mismatch')
    with zipfile.ZipFile(p) as z:
        if z.testzip() is not None or member not in z.namelist():raise ValueError('ZIP member/CRC failure')
        return json.loads(z.read(member))
def key(r):return tuple(sorted((tuple(r['a']),tuple(r['b']))))
def block(r):return r['continent'],tuple(r['block'])
def prepare(frame,reach):
    if frame['version']!='frozen-hwi-537-model-frame-v1' or frame['n']!=537:raise ValueError('Original frame mismatch')
    if reach['version']!='railstatus-component-reach-v1' or not reach['exact_crossing_and_grid_km_replay'] or reach['n_supported_edges']!=1645:raise ValueError('Connector reach mismatch')
    rr={key(r):r for r in reach['edges']}
    ff={y:{key(r):r for r in rows} for y,rows in frame['years'].items()}
    if set(ff)!= {'2023','2024','2025'} or any(len(v)!=537 or set(v)!=set(ff['2025']) for v in ff.values()) or len(rr)!=1645 or not set(ff['2025'])<=set(rr):raise ValueError('Boundary mismatch')
    out=[]
    for k,r in sorted(ff['2025'].items()):
        if any(block(v[k])!=block(r) for v in ff.values()):raise ValueError('Block mismatch')
        q=rr[k];row={'a':list(k[0]),'b':list(k[1]),'continent':r['continent'],'block':r['block']}
        for c in CATS:
            x=q[c]
            if any(int(v[k]['cross_'+c])!=int(x['crossings']>0) for v in ff.values()) or not math.isfinite(x['reach_km']) or x['reach_km']<0 or (x['reach_km']>0)!=(x['crossings']>0):raise ValueError('Crossing/reach replay mismatch')
            row[c]={'crossings':x['crossings'],'reach_km':x['reach_km']}
        out.append(row)
    if support(out,'all')!={'boundaries':537,'blocks':72,'active_varying_blocks':29}:raise ValueError('Frozen support changed')
    return out
def cell(lon,lat):
    x,y=FWD.transform(lon,lat)
    return (math.floor((x-ORIGIN[0])/W),math.floor((y-ORIGIN[1])/W))
def window_geometry(k,frac):
    a,b=k
    if abs(a[0]-b[0])+abs(a[1]-b[1])!=1:raise ValueError('Not an adjacent boundary')
    vertical=a[0]!=b[0]
    if vertical:
        x=ORIGIN[0]+W*max(a[0],b[0]);y=ORIGIN[1]+W*(a[1]+frac)
    else:
        x=ORIGIN[0]+W*(a[0]+frac);y=ORIGIN[1]+W*max(a[1],b[1])
    lon,lat=INV.transform(x,y)
    if not math.isfinite(lon+lat) or abs(lat)>75 or not -180<lon<180:return None,'geographic_limit'
    crs=f'+proj=aeqd +lat_0={lat:.12f} +lon_0={lon:.12f} +datum=WGS84 +units=m +no_defs'
    inv=Transformer.from_crs(crs,4326,always_xy=True)
    # Check opposing pixel-face centers and both corners of each face lie in
    # the intended opposite cells (no clipping or selecting by cover).
    faces=([(s*495,v) for s in (-1,1) for v in (-495,0,495)] if vertical else [(v,s*495) for s in (-1,1) for v in (-495,0,495)])
    cc=[cell(*inv.transform(*p)) for p in faces]
    if set(cc[:3])!={a} or set(cc[3:])!={b}:return None,'window_faces_not_opposite_cells'
    bounds=transform_bounds(crs,'EPSG:4326',-HALF,-HALF,HALF,HALF,densify_pts=9)
    if bounds[0]>=bounds[2] or bounds[0]<=-180 or bounds[2]>=180:return None,'dateline_limit'
    return (crs,bounds,vertical),'complete'
def patch_metrics(arr,vertical):
    if arr.shape!=(SIZE,SIZE):raise ValueError('Grid shape mismatch')
    if not np.isin(arr,CLASSES).all():return None
    out={}
    for name,codes in MASKS.items():
        mask=np.isin(arr,codes);L,n=label(mask,structure=NEIGH)
        left,right=(L[:,0],L[:,-1]) if vertical else (L[0,:],L[-1,:])
        common=np.intersect1d(np.unique(left),np.unique(right))
        common=common[common>0]
        area=float(mask.mean());span=float(np.isin(L,common).mean())
        if not 0<=span<=area<=1:raise ValueError('Invalid spanning fraction')
        out[name]={'cover_fraction':area,'spanning_area_fraction':span,'spanning_patch_present':bool(len(common))}
    return out
def measure(tiles,geom,cover):
    crs,bounds,vertical=geom
    arr=np.zeros((SIZE,SIZE),dtype=np.uint8)
    for south,west,k in cover.tile_keys(bounds):
        ds=tiles.open(south,west,k)
        l=max(bounds[0],ds.bounds.left);b=max(bounds[1],ds.bounds.bottom)
        r=min(bounds[2],ds.bounds.right);t=min(bounds[3],ds.bounds.top)
        if not l<r or not b<t:continue
        raw=from_bounds(l,b,r,t,ds.transform)
        i0=max(0,math.floor(raw.col_off)-2);j0=max(0,math.floor(raw.row_off)-2)
        i1=min(ds.width,math.ceil(raw.col_off+raw.width)+2);j1=min(ds.height,math.ceil(raw.row_off+raw.height)+2)
        if i1<=i0 or j1<=j0:continue
        win=Window(i0,j0,i1-i0,j1-j0);src=ds.read(1,window=win)
        reproject(src,arr,src_transform=ds.window_transform(win),src_crs=ds.crs,
                  src_nodata=0,dst_transform=DST,dst_crs=crs,dst_nodata=0,
                  resampling=Resampling.nearest,init_dest_nodata=False,num_threads=1)
    valid=float(np.isin(arr,CLASSES).mean())
    # Strict all-valid gate: unknown cells cannot be treated as barriers.
    z=patch_metrics(arr,vertical)
    if z is None:return {'status':'incomplete_class_grid','valid_fraction':valid}
    return {'status':'complete','valid_fraction':valid,'metrics':z}
def support(rows,field):
    rr=rows if field=='all' else [r for r in rows if r[field]]
    by=collections.defaultdict(set)
    for r in rr:by[block(r)].add(int(r['active_normal']['crossings']>0))
    return {'boundaries':len(rr),'blocks':len(by),'active_varying_blocks':sum(len(x)>1 for x in by.values())}
def gate(s):return s['boundaries']>=100 and s['active_varying_blocks']>=20
def selftest():
    # Continuous strip, disjoint patches, diagonal contacts (4-neighbour),
    # both orientations; no missing pixels can pass.
    A=np.full((SIZE,SIZE),40,dtype=np.uint8);A[40:50,:]=10
    x=patch_metrics(A,True);assert x['woody']=={'cover_fraction':.1,'spanning_area_fraction':.1,'spanning_patch_present':True}
    assert not patch_metrics(A,False)['woody']['spanning_patch_present']
    A[40:50,50]=40;assert patch_metrics(A,True)['woody']['spanning_area_fraction']==0
    A[:]=40;np.fill_diagonal(A,30);assert not patch_metrics(A,True)['low_natural_vegetation']['spanning_patch_present']
    A[0,0]=0;assert patch_metrics(A,True) is None
    for k in (((60,60),(61,60)),((60,60),(60,61))):
        for frac in FRACTIONS:assert window_geometry(k,frac)[1]=='complete'
    print('Synthetic patch topology and opposite-cell geometry tests passed',flush=True)
def main():
    import rasterio
    p=argparse.ArgumentParser()
    for k in ('helpers','frame','reach','out'):p.add_argument('--'+k,type=pathlib.Path)
    p.add_argument('--self-test',action='store_true')
    p.add_argument('--geometry-only',action='store_true')
    a=p.parse_args();selftest()
    if a.self_test:return
    rows=prepare(load(a.frame,FRAME_SHA,'frozen_hwi_537_frame.json'),load(a.reach,REACH_SHA,'rail_component_reach.json'))
    # No outcome values used; all nine fixed windows attempted even if a
    # previous window fails. Do not substitute other locations or tiles.
    geoms={}
    for r in rows:
        q=[window_geometry(key(r),f) for f in FRACTIONS];geoms[key(r)]=q
        r['geometry_complete']=all(s=='complete' for _,s in q)
        r['geometry_reasons']=dict(collections.Counter(s for _,s in q))
    pre=support(rows,'geometry_complete');print(json.dumps({'geometry_support':pre}),flush=True)
    out={'version':'hwi-boundary-vegetation-patch-continuity-v1','frame_sha256':FRAME_SHA,'reach_sha256':REACH_SHA,'geometry_support':pre,'window_fractions':list(FRACTIONS),'window_m':1000,'pixel_m':10,'masks':MASKS,'connectivity':'4-neighbour','rows':rows,
         'limits':['Nine systematic samples on each projected shared edge independent of railway location; not whole-boundary coverage, actual rail-aligned habitat or observed movement.','Nearest-neighbour WorldCover 2021 v200 classification on local AEQD grid; raster resolution and categorical errors limit inferred connectivity.','Woody tree+mangrove and low-natural shrub+grass are separate mapped vegetation masks, not species-specific suitable habitats.','All nine windows must pass complete source-class support; missing source remains missing, no substitute windows.','Connector reach includes branches and connections outside endpoint cells; not a continuous rail or habitat path. 2021 cover versus 2026 map.','No biological fit or raw coordinates exported.']}
    if a.geometry_only or not gate(pre):out['status']='geometry_only' if a.geometry_only else 'insufficient_geometry'
    else:
        sys.path.append(str(a.helpers.resolve()))
        import analyze_world_railstatus_local_worldcover as cover
        tiles=cover.Tiles()
        try:
            with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN='EMPTY_DIR',GDAL_HTTP_TIMEOUT='45',GDAL_HTTP_MAX_RETRY='1',CPL_VSIL_CURL_ALLOWED_EXTENSIONS='.tif'):
                for i,r in enumerate(rows,1):
                    result=[]
                    for f,(geom,reason) in zip(FRACTIONS,geoms[key(r)]):
                        if geom is None:v={'status':reason}
                        else:
                            try:v=measure(tiles,geom,cover)
                            except Exception as e:v={'status':'source_or_geometry_error','error_type':type(e).__name__}
                        result.append(dict(fraction=f,**v))
                    r['windows']=result;r['measurement_complete']=all(q['status']=='complete' for q in result)
                    if r['measurement_complete']:
                        r['measurement']={m:{v:float(np.mean([q['metrics'][m][v] for q in result])) for v in ('cover_fraction','spanning_area_fraction','spanning_patch_present')} for m in MASKS}
                    else:r['measurement']=None
                    if i%25==0:print(json.dumps({'boundaries_attempted':i,'complete':sum(r.get('measurement_complete',False) for r in rows),'tiles':len(tiles.receipts)}),flush=True)
        finally:tiles.close()
        post=support(rows,'measurement_complete');out.update(status='measured' if gate(post) else 'insufficient_measurement',measurement_support=post,tile_receipts=tiles.receipts,window_status_counts=dict(collections.Counter(q['status'] for r in rows for q in r['windows'])))
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print(json.dumps({k:v for k,v in out.items() if k not in ('rows','tile_receipts')},allow_nan=False),flush=True)
if __name__=='__main__':main()
