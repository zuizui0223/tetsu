#!/usr/bin/env python3
"""Historical Canadian abandoned-corridor physical change, frozen before imagery.
Documented ABNDND abandonment-date field, not verified actual final train.
Replays 54 components/162 sites; exact shared GLC_FCS30D method as US cohort.
"""
import argparse,collections,hashlib,json,math,pathlib,sys,urllib.parse,zipfile
import numpy as np
from scipy.stats import t
from shapely.geometry import box
from shapely.ops import transform
from shapely.strtree import STRtree
from audit_canada_modern_rail_support import historical,modern,select,summarize,INV
from audit_canada_abandonment_geometry import retrieve,read,PID,SHA
from audit_denmark_canada_rail_history import CANADA,fetch
DOC_SHA="2e4d2f6cca2664173d90326fe937087ecbd526090059fbf08ecfc81f1c3695da"
PRE_SHA="148692184533f26aeb0932134b4f8b60cb801d207b3ea570f4118c956d0aa990"
YEARS={1991:12,1992:11,1993:9,1994:11,1995:4,1996:6,1997:1}
NAMES=("forest","impervious")
def check_source_document():
    u=CANADA+'/api/datasets/:persistentId/versions/2.0?'+urllib.parse.urlencode({'persistentId':PID})
    raw,rc=fetch(u,4_000_000);v=json.loads(raw)['data']
    if v.get('versionNumber')!=2 or v.get('versionMinorNumber')!=0:raise ValueError('Wrong version')
    f=[f for f in v['files'] if f['dataFile']['filename']=='Historical Railways Distribution Info.doc']
    if len(f)!=1 or f[0].get('restricted') or f[0]['dataFile'].get('restricted'):raise ValueError('Original documentation unavailable')
    b,receipt=fetch(CANADA+'/api/access/datafile/'+str(f[0]['dataFile']['id']),1_000_000)
    if hashlib.sha256(b).hexdigest()!=DOC_SHA or hashlib.md5(b).hexdigest()!="fc6ee079926da1aca843cb8f8bb3c53f":raise ValueError('Original document changed')
    return receipt
def prior(path):
    if hashlib.sha256(path.read_bytes()).hexdigest()!=PRE_SHA:raise ValueError('Prior geometry ZIP changed')
    with zipfile.ZipFile(path) as z:
        if z.testzip():raise ValueError('Bad prior ZIP CRC')
        files=[n for n in z.namelist() if n.endswith('canada_geometry.json')]
        if len(files)!=1:raise ValueError('Wrong prior artifact')
        return json.loads(z.read(files[0]))
def equal(a,b):
    if isinstance(a,dict):
        if set(a)!=set(b):raise ValueError('Replay keys changed')
        for k in a:equal(a[k],b[k])
    elif isinstance(a,(float,int)) and not isinstance(a,bool):
        if not math.isclose(a,b,abs_tol=1e-7,rel_tol=1e-10):raise ValueError('Replay numeric mismatch')
    elif a!=b:raise ValueError('Replay support mismatch')
def local_lines(trees,geo,p):
    r=box(p.x-1000,p.y-1000,p.x+1000,p.y+1000);out=[]
    for tree,gg in zip(trees,geo):
        for i in tree.query(r,predicate='intersects'):
            g=gg[int(i)].intersection(r)
            if not g.is_empty:out.append(('rail',transform(INV.transform,g)))
    return out
def aggregate(case,vals):
    row={k:case[k] for k in ('year','block','km')}
    for e in ('near','background'):
        row[e]={name:{k:float(np.mean([v[e][name][k] for v in vals])) for k in vals[0][e][name]} for name in NAMES}
    return row
def inference(rows):
    by=collections.defaultdict(list)
    for r in rows:by[r['block']].append(r)
    support={'components':len(rows),'blocks':len(by)}
    if len(rows)<25 or len(by)<8:return dict(support,status='insufficient support')
    def delta(r,n,m):return r['near'][n][m]-r['background'][n][m]
    def effect(v,crit):
        v=np.asarray(v);m=float(v.mean());se=float(v.std(ddof=1)/np.sqrt(len(v)))
        return {'estimate':m,'interval':[m-crit*se,m+crit*se],'positive_blocks':int((v>0).sum()),'negative_blocks':int((v<0).sum())}
    B=len(by);crit=t.ppf(1-.05/(2*2),B-1);nom=t.ppf(.975,B-1)
    out={}
    for met in ('span_minus_pre','post_minus_pre'):
        X=np.array([[np.mean([delta(r,n,met) for r in rr]) for n in NAMES] for rr in by.values()])
        out[met]={n:{'pointwise':effect(X[:,j],nom),'family95_two_endpoints':effect(X[:,j],crit)} for j,n in enumerate(NAMES)}
        # Forest gain and impervious loss are oriented in predicted recovery direction.
        # Difference in fraction-change accelerations, not normalized recovery rates.
        out[met]['forest_gain_minus_impervious_loss']=effect(X[:,0]+X[:,1],nom)
        out[met]['block_mean_vectors']=X.tolist()
    return dict(support,status='estimated',effects=out)
def selftest():
    rr=[]
    for b in range(10):
        for i in range(3):
            rr.append({'block':(b,0),'near':{'forest':{'span_minus_pre':.02,'post_minus_pre':.03},'impervious':{'span_minus_pre':-.01,'post_minus_pre':-.02}},'background':{n:{'span_minus_pre':0.,'post_minus_pre':0.} for n in NAMES}})
    a=inference(rr)
    assert a['status']=='estimated' and abs(a['effects']['span_minus_pre']['forest_gain_minus_impervious_loss']['estimate']-.01)<1e-12
    assert inference(rr[:10])['status']=='insufficient support'
    print('Canadian physical endpoint synthetic tests passed',flush=True)
def main():
    p=argparse.ArgumentParser();p.add_argument('--selftest',action='store_true')
    for k in ('helpers','rail-dir','census','prior','out'):p.add_argument('--'+k,type=pathlib.Path)
    a=p.parse_args();selftest()
    if a.selftest:return
    sys.path.insert(0,str(a.helpers.resolve()))
    import rasterio
    import analyze_japan_terminal_glcfcs30d as glc
    from build_global_Overture_physical_connector_components_v361 import validate_files
    doc=check_source_document();old=prior(a.prior);raw,receipt=retrieve();hist,hqa=read(raw);cases=historical(hist)
    paths=validate_files(a.rail_dir,json.loads(a.census.read_text()))
    act,ina,mqa=modern(paths,cases);stage,chosen,trace=select(cases,act,ina)
    pre=summarize(stage,chosen);equal(json.loads(json.dumps(pre)),old['geometry_support'])
    # JSON year keys become strings in prior archive.
    if len(chosen)!=54 or sum(len(r['points']) for r in chosen)!=162 or len({r['block'] for r in chosen})!=30 or dict(collections.Counter(r['year'] for r in chosen))!=YEARS:raise ValueError('Frozen 54/162 selection changed')
    if not pre['geometry_gate_25_8']:raise ValueError('Frozen geometry gate failed')
    out={'version':'canada-historical-abandonment-glc-physical-v1','source_receipt':receipt,'source_doc_receipt':doc,'prior_sha256':PRE_SHA,'historical_qa':hqa,'map_qa':mqa,'geometry_support':pre,
        'limits':['Documented historical abandonment date, not observed final train or physical track removal.','Same-year geometry components, not independent legal events; present-day map exclusion selects on future geography.','Near/background and pretrend not external active-line controls. 30m land-cover classes cannot resolve track/verge structure or actual plant species, height, or succession.','Separate forest and impervious fraction changes on same aligned valid pixels; signed difference is not a calibrated recovery-rate contrast.','Two primary endpoints corrected within the declared family; other metrics descriptive or exploratory. No raw locations/geometry or source redistribution.']}
    # Canadian source domain conservatively covers all selected point offsets.
    idx,rc=glc.catalog(region=(-180,-40,30,80))
    if rc.get('sha256')!='6d5253152a309f8d997eb6e3e5596e5d8a114e8d6988cfb6c0622575a2b8f221':raise ValueError('Original GLC catalog bytes changed')
    out['catalog_receipt']=rc
    geo=[act,ina,[r[0] for r in hist]];trees=[STRtree(v) for v in geo]
    status=collections.Counter();rows=[];ts=glc.Tiles(idx)
    try:
        with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR",GDAL_HTTP_TIMEOUT="30",GDAL_HTTP_MAX_RETRY="0",CPL_VSIL_CURL_ALLOWED_EXTENSIONS=".tif",GDAL_CACHEMAX=128_000_000):
            for r in chosen:
                ep=glc.epochs(r['year']);vals=[]
                if ep is None:raise ValueError('Frozen epoch changed')
                for point in r['points']:
                    lon,lat=INV.transform(point.x,point.y)
                    try:v,z=glc.windows(ts,ep,lon,lat,local_lines(trees,geo,point))
                    except Exception as e:
                        v,z=None,'source_or_geometry_error_'+type(e).__name__
                        if sum(n for k,n in status.items() if 'error' in k)<2:print(json.dumps({'error_type':type(e).__name__,'reason':str(e)[:250]}),flush=True)
                    status[z]+=1
                    if v is not None:vals.append(v)
                if len(vals)==len(r['points']):rows.append(aggregate(r,vals))
                if len(rows)>0 and len(rows)%10==0:print(json.dumps({'complete_components':len(rows),'site_status':dict(status)}),flush=True)
                if sum(n for k,n in status.items() if 'error' in k)>=12 and status['complete']==0:
                    out['early_stop']='12 errors and zero complete sites';break
    finally:ts.close()
    out.update(site_status=dict(status),complete_support={'components':len(rows),'blocks':len({r['block'] for r in rows}),'sites':len(rows)*3},tile_receipts=ts.receipts,original_method=glc.summarize(rows),inference=inference(rows))
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False));print(json.dumps({k:v for k,v in out.items() if k!='tile_receipts'},allow_nan=False),flush=True)
if __name__=='__main__':main()
