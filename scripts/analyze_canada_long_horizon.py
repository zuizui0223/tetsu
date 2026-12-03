#!/usr/bin/env python3
"""Long-horizon Canadian corridor cover trajectory, fixed before new outcomes.
Same selected 54 components/162 sites; first reproduce short-window 46/28.
Primary: signed near-background change in forest/impervious, 1990-2020.
No causal recovery or actual final train inference. No raw pixels exported.
"""
import argparse,collections,hashlib,json,math,pathlib,sys,zipfile
import numpy as np
from scipy.stats import t
from shapely.geometry import box
from shapely.ops import transform,unary_union
from shapely.strtree import STRtree
from shapely import points,distance
from pyproj import Transformer
import rasterio
from rasterio.windows import from_bounds,Window
from analyze_canada_abandonment_glcfcs30d import (prior,equal,check_source_document,local_lines,aggregate,inference,PRE_SHA)
from audit_canada_modern_rail_support import historical,modern,select,summarize,INV
from audit_canada_abandonment_geometry import retrieve,read
SHORT_SHA='2ee728a472c899fe914309e210e9fb19f021b66cbece00afd6a1b35b5f13cb40'
YEARS=(1985,1990,2000,2010,2020)
NAMES=('forest','impervious')
def load_short(path):
    if hashlib.sha256(path.read_bytes()).hexdigest()!=SHORT_SHA:raise ValueError('Short-window archive SHA changed')
    with zipfile.ZipFile(path) as z:
        if z.testzip():raise ValueError('Short-window ZIP CRC failure')
        n=[x for x in z.namelist() if x.endswith('canada_abandonment_glc.json')]
        if len(n)!=1:raise ValueError('Short-window archive schema')
        return json.loads(z.read(n[0]))
def extract(glc,tiles,lon,lat,lines):
    # Identical fixed zone geometry, aligned tile grids, and validity rules as
    # original glc.windows, generalized from four to five fixed epochs.
    tf=Transformer.from_crs(4326,f'+proj=aeqd +lat_0={lat} +lon_0={lon} +datum=WGS84 +units=m +no_defs',always_xy=True)
    dy=.006;dx=dy/math.cos(math.radians(abs(lat)+dy))
    bounds=(lon-dx,lat-dy,lon+dx,lat+dy)
    rail=unary_union([transform(tf.transform,g) for _,g in lines])
    if rail.is_empty:raise ValueError('Missing historical line')
    data=[];ww=[];nn=[];bb=[];aa=[]
    for w in range(math.floor(bounds[0]/5)*5,math.floor(bounds[2]/5)*5+1,5):
        for n in range((math.floor(bounds[1]/5)+1)*5,(math.floor(bounds[3]/5)+1)*5+1,5):
            left=max(bounds[0],w);right=min(bounds[2],w+5)
            bottom=max(bounds[1],n-5);top=min(bounds[3],n)
            if not left<right or not bottom<top:continue
            ds=tiles.open(YEARS[0],w,n)
            raw=from_bounds(left,bottom,right,top,ds.transform)
            i=max(0,math.floor(raw.col_off));k=max(0,math.floor(raw.row_off))
            i1=min(ds.width,math.ceil(raw.col_off+raw.width));k1=min(ds.height,math.ceil(raw.row_off+raw.height))
            win=Window(i,k,i1-i,k1-k);tr=ds.window_transform(win)
            v=[]
            for yr in YEARS:
                dd=tiles.open(yr,w,n)
                if dd.transform!=ds.transform or dd.shape!=ds.shape:raise ValueError('Temporal grid changed')
                v.append(dd.read(1,window=win))
            iy,ix=np.indices(v[0].shape);lo=tr.c+(ix+.5)*tr.a;la=tr.f+(iy+.5)*tr.e
            tile=(lo>=w)&(lo<w+5)&(la>n-5)&(la<=n)
            x,y=tf.transform(lo,la);rad=np.hypot(x,y)
            near=tile&(rad<=glc.NEAR)
            ann=tile&(rad>=glc.INNER)&(rad<=glc.OUTER);bg=ann.copy()
            if ann.any():bg[ann]=distance(points(x[ann],y[ann]),rail)>=glc.EXCLUDE
            data.append(np.stack(v).reshape(len(YEARS),-1));ww.append(np.cos(np.radians(la)).ravel())
            nn.append(near.ravel());bb.append(bg.ravel());aa.append(ann.ravel())
    if not data:return None,'no_pixels'
    z=np.concatenate(data,axis=1);weight=np.concatenate(ww);near,bg,ann=map(np.concatenate,(nn,bb,aa))
    if near.sum()<30 or ann.sum()<100:return None,'insufficient_pixel_geometry'
    if weight[bg].sum()<.5*weight[ann].sum():return None,'insufficient_background'
    valid=np.all(np.isin(z,list(glc.VALID)),axis=0);out={}
    for label,mask in (('near',near),('background',bg)):
        if weight[valid&mask].sum()<.95*weight[mask].sum():return None,'invalid_temporal_pixels'
        zz=z[:,valid&mask];w=weight[valid&mask];den=w.sum()
        out[label]={}
        for name in NAMES:
            present=np.isin(zz,list(glc.OUTCOMES[name]))
            out[label][name]=(present*w).sum(axis=1).tolist()
            out[label][name]=[float(x/den) for x in out[label][name]]
    return out,'complete'
def summarize_long(rows):
    by=collections.defaultdict(list)
    for r in rows:by[r['block']].append(r)
    B=len(by);support={'components':len(rows),'blocks':B}
    if len(rows)<25 or B<8:return dict(support,status='insufficient')
    # block x zone x class x year, exact same support for all outcomes.
    v=np.array([np.mean([r['profiles'] for r in rr],axis=0) for rr in by.values()])
    d=v[:,0]-v[:,1];df=B-1
    def estimate(x,family=1):
        m=x.mean(axis=0);se=x.std(axis=0,ddof=1)/np.sqrt(B);h=t.ppf(1-.05/(2*family),df)*se
        return {'estimate':m.tolist(),'interval95':np.stack((m-h,m+h),axis=-1).tolist(),'family_size':family}
    # Primary signed differences (forest increase and impervious decrease).
    orient=np.array([1.,-1.]);primary=(d[:,:,4]-d[:,:,1])*orient
    out={'status':'estimated',**support,'years':YEARS,'axes':NAMES,'zones':['near','background'],
         'near_background_profiles':estimate(d,10),'absolute_cover_profiles':estimate(v,20),
         'primary_1990_to_2020_signed_change':estimate(primary,2),
         'baseline_absolute_gap_1990':estimate(np.abs(d[:,:,1]),2),
         'absolute_gap_reduction_1990_to_2020':estimate(np.abs(d[:,:,1])-np.abs(d[:,:,4]),2),
         'pre_1985_1990_rate_per5':estimate((d[:,:,1]-d[:,:,0])*orient,2),
         'early_1990_2000_rate_per5':estimate((d[:,:,2]-d[:,:,1])*orient*.5,2),
         'late_2010_2020_rate_per5':estimate((d[:,:,4]-d[:,:,3])*orient*.5,2),
         'late_minus_early_rate_per5':estimate(((d[:,:,4]-d[:,:,3])-(d[:,:,2]-d[:,:,1]))*orient*.5,2),
         'signed_forest_minus_impervious_change':estimate(primary[:,0]-primary[:,1]),
         'anonymous_block_profiles':v.tolist()}
    return out
def selftest():
    a=np.zeros((2,2,5));a[0,0]=[.1,.1,.2,.3,.4];a[0,1]=[.2,.2,.1,.1,.1]
    rows=[{'block':(i//3,0),'profiles':a} for i in range(30)]
    r=summarize_long(rows)
    assert np.allclose(r['primary_1990_to_2020_signed_change']['estimate'],[.3,.1])
    assert summarize_long(rows[:10])['status']=='insufficient'
    print('Long-horizon common support synthetic test passed',flush=True)
def main():
    p=argparse.ArgumentParser()
    for k in ('helpers','rail-dir','census','prior','short','out'):p.add_argument('--'+k,type=pathlib.Path)
    p.add_argument('--selftest',action='store_true');a=p.parse_args();selftest()
    if a.selftest:return
    sys.path.append(str(a.helpers.resolve()))
    import analyze_japan_terminal_glcfcs30d as glc
    from build_global_Overture_physical_connector_components_v361 import validate_files
    check_source_document();old=prior(a.prior);short=load_short(a.short)
    raw,receipt=retrieve();hist,hqa=read(raw);cases=historical(hist)
    paths=validate_files(a.rail_dir,json.loads(a.census.read_text()));act,ina,mqa=modern(paths,cases)
    stage,chosen,trace=select(cases,act,ina)
    pre=summarize(stage,chosen);equal(json.loads(json.dumps(pre)),old['geometry_support'])
    if len(chosen)!=54 or sum(len(r['points']) for r in chosen)!=162:raise ValueError('Frozen geometry changed')
    idx,rc=glc.catalog(region=(-180,-40,30,80))
    if rc.get('sha256')!='6d5253152a309f8d997eb6e3e5596e5d8a114e8d6988cfb6c0622575a2b8f221':raise ValueError('Catalog changed')
    geo=[act,ina,[r[0] for r in hist]];trees=[STRtree(v) for v in geo];ts=glc.Tiles(idx)
    short_rows=[];long_rows=[];sqa=collections.Counter();lqa=collections.Counter()
    try:
        with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN='EMPTY_DIR',GDAL_HTTP_TIMEOUT='30',GDAL_HTTP_MAX_RETRY='0',CPL_VSIL_CURL_ALLOWED_EXTENSIONS='.tif',GDAL_CACHEMAX=128_000_000):
            for r in chosen:
                ep=glc.epochs(r['year']);sv=[];lv=[];sites=[]
                for pt in r['points']:
                    lon,lat=INV.transform(pt.x,pt.y);ls=local_lines(trees,geo,pt)
                    s,reason=glc.windows(ts,ep,lon,lat,ls);sqa[reason]+=1
                    if s is not None:sv.append(s);sites.append((lon,lat,ls))
                if len(sv)!=len(r['points']):continue
                short_rows.append(aggregate(r,sv))
                for lon,lat,ls in sites:
                    try:v,reason=extract(glc,ts,lon,lat,ls)
                    except Exception as e:
                        v,reason=None,'source_error_'+type(e).__name__
                        if sum(n for k,n in lqa.items() if 'error' in k)<2:print(json.dumps({'source_error':str(e)[:200]}),flush=True)
                    lqa[reason]+=1
                    if v is not None:lv.append([[v[z][n] for n in NAMES] for z in ('near','background')])
                if len(lv)==len(r['points']):long_rows.append({'block':r['block'],'profiles':np.mean(lv,axis=0)})
    finally:ts.close()
    if len(short_rows)!=46 or len({r['block'] for r in short_rows})!=28 or dict(sqa)!=short['site_status']:raise ValueError('Short-window support changed')
    replay=inference(short_rows)
    equal(replay['status'],short['inference']['status'])
    for met in replay['effects']:
        for n in NAMES:
            equal(replay['effects'][met][n],short['inference']['effects'][met][n])
    for k,v in short['tile_receipts'].items():
        if k not in ts.receipts:raise ValueError('Prior tile missing')
        equal(ts.receipts[k],v)
    out={'version':'canada-long-horizon-trajectory-v1','short_sha':SHORT_SHA,'prior_sha':PRE_SHA,'geometry_support':pre,'short_replayed':True,'short_site_status':dict(sqa),'long_site_status':dict(lqa),'tile_receipts':ts.receipts,'analysis':summarize_long(long_rows),'limits':['New exploratory long-horizon endpoint on the fixed Canadian cohort; not independent replication.','1990 baseline before all recorded dates; 2020 23-29 years after dates. Pretrend diagnostic, no external active control and no extrapolation of linear pretrend.','Five common valid epochs, only original complete short-window components considered; all three fixed sites required.','Equal geographic blocks; forest/impervious signed change is not recovery toward background without baseline gap and absolute-gap diagnostics.','No actual final train, track removal, plant composition or causal recovery identified.']}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False));print(json.dumps({k:v for k,v in out.items() if k!='tile_receipts'},allow_nan=False),flush=True)
if __name__=='__main__':main()
