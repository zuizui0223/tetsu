#!/usr/bin/env python3
"""Replay scoped paired geometry; correct the earlier single-tangent edge test.
Frozen 256 scoped pairs, same nine cross-track points and 500m pseudo-controls.
No new selection after imagery. Actual operations and edge use unverified.
"""
import argparse,collections,hashlib,json,math,pathlib,sys,zipfile
import numpy as np
from scipy.stats import t
from pyproj import Transformer
from shapely.geometry import LineString
from shapely.ops import transform,unary_union
import analyze_scoped_paired_worldcover as sp
SCOPED_SHA='7183bb7b21e8477c4c213042b2d296095ebef3ad355a501136c1c782fe5b9bf0'
EDGE_SHA='dc48493c8e5c4b521e1b5ad8c376d0520364005e5acab5f67da7d2d820a7cfdc'
METRICS=(('natural_open','any_edge'),('all_open','any_edge'),('all_open','built_center'))
NAMES=('natural_edge','all_open_edge','built_center')
def load(path,sha,member):
    if hashlib.sha256(path.read_bytes()).hexdigest()!=sha:raise ValueError('Source ZIP SHA changed')
    with zipfile.ZipFile(path) as z:
        if z.testzip() is not None:raise ValueError('Bad ZIP CRC')
        ns=[n for n in z.namelist() if n.endswith(member)]
        if len(ns)!=1:raise ValueError('Archive schema')
        return json.loads(z.read(ns[0]))
def scoped_layout(xy,cat,lines,background,single,old):
    lon,lat=xy
    fwd=Transformer.from_crs(4326,f'+proj=aeqd +lat_0={lat} +lon_0={lon} +datum=WGS84 +units=m +no_defs',always_xy=True)
    rev=Transformer.from_crs(fwd.target_crs,4326,always_xy=True)
    own=[p for c,g in lines if c==cat for p in old.line_parts(transform(fwd.transform,g))]
    if not own:return None,'no_matching_line'
    direction,reason=single.tangent(own)
    if direction is None:return None,reason
    ux,uy=direction;vx,vy=-uy,ux
    # Keep original full railway geometry for pseudo-control clearance.
    rail=unary_union([transform(fwd.transform,g) for c,g in background])
    out={}
    for label,off in (('rail',0),('control_left',-old.CONTROL),('control_right',old.CONTROL)):
        z=[(vx*(b+off),vy*(b+off)) for b in old.CROSS]
        if label!='rail' and rail.distance(LineString(z))<old.MIN_CONTROL_CLEARANCE:continue
        out[label]=[rev.transform(x,y) for x,y in z]
    return out,'complete'
def family(rows,controls):
    by=collections.defaultdict(list)
    for r in rows:
        if not all('rail' in r[k] for k in ('active','inactive')):continue
        if controls and not all(z in r[k] for k in ('active','inactive') for z in ('control_left','control_right')):continue
        v=[]
        for d,m in METRICS:
            x=r['active']['rail'][d][m]-r['inactive']['rail'][d][m]
            if controls:x-=sum(r['active'][z][d][m]-r['inactive'][z][d][m] for z in ('control_left','control_right'))/2
            v.append(x)
        by[tuple(r['block1000'])].append(v)
    G=len(by);n=sum(map(len,by.values()))
    if G<20 or n<50:return {'status':'insufficient','pairs':n,'blocks':G}
    x=np.array([np.mean(v,axis=0) for v in by.values()]);mu=x.mean(0);se=x.std(0,ddof=1)/math.sqrt(G)
    def est(crit):return {k:{'estimate':float(mu[i]),'interval95':[float(mu[i]-crit*se[i]),float(mu[i]+crit*se[i])]} for i,k in enumerate(NAMES)}
    return {'status':'estimated','pairs':n,'blocks':G,'pointwise':est(t.ppf(.975,G-1)),'family95_three':est(t.ppf(1-.05/6,G-1))}
def main():
    p=argparse.ArgumentParser()
    for k in ('helpers','edge-helpers','rail-dir','census','status','previous','scoped','old-edge','out'):p.add_argument('--'+k,type=pathlib.Path)
    p.add_argument('--selftest',action='store_true');a=p.parse_args()
    sys.path.extend([str(a.helpers.resolve()),str(a.edge_helpers.resolve())])
    import audit_world_railstatus_local_pair_support as geom
    import analyze_world_railstatus_local_worldcover as cover
    import analyze_single_rail_forest_edge as single
    import analyze_paired_rail_forest_edge as old
    import rasterio
    single.selftest();sp.selftest(geom)
    if a.selftest:return
    base=sp.load(a.previous);sc=load(a.scoped,SCOPED_SHA,'scoped_paired_worldcover.json');oe=load(a.old_edge,EDGE_SHA,'single_tangent_edge.json')
    if sc['status']!='analyzed' or len(sc['rows'])!=256 or oe['version']!='paired-rail-single-transect-v2':raise ValueError('Prior output schema')
    sp.equal(old.evaluate(oe['rows']),oe['result'])
    status=json.loads(a.status.read_text());paths=geom.validate_files(a.rail_dir,json.loads(a.census.read_text()))
    lengths,cq=geom.census(paths,status);os,ns=sp.draw_both(paths,lengths[geom.INACTIVE],geom,cover)
    ol,nl,bg,lq,no,nn=sp.local_both(paths,os,ns,geom)
    op,oq,ot=sp.select(os,ol,geom,cover);npairs,nq,nt=sp.select(ns,nl,geom,cover)
    sp.equal(oq,sc['geometry']['old_pair_reasons']);sp.equal(nq,sc['geometry']['scoped_pair_reasons'])
    if len(op)!=126 or ot!=126 or len(npairs)!=256 or nt!=533 or no!=5618 or nn!=8078:raise ValueError('Frozen frame failed replay')
    if {r['draw'] for r in op}!={r['draw'] for r in oe['rows']} or {r['draw'] for r in npairs}!={r['draw'] for r in sc['rows']}:raise ValueError('Original selected IDs changed')
    prev={r['draw']:r for r in oe['rows']};sr={r['draw']:r for r in sc['rows']}
    for r in npairs:sp.equal([k//10 for k in r['block100']],sr[r['draw']]['block1000'])
    tiles=cover.Tiles();rows=[];counts=collections.Counter()
    try:
        with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN='EMPTY_DIR',GDAL_HTTP_TIMEOUT='45',GDAL_HTTP_MAX_RETRY='1',CPL_VSIL_CURL_ALLOWED_EXTENSIONS='.tif'):
            for pair in npairs:
                i=pair['draw'];r={'draw':i,'block1000':[k//10 for k in pair['block100']]}
                for k,c in (('active',geom.ACTIVE),('inactive',geom.INACTIVE)):
                    r[k]={}
                    pos,reason=scoped_layout(pair[k],c,nl[i],bg[i],single,old)
                    counts[k+':'+reason]+=1
                    if pos is None:continue
                    for label,coords in pos.items():
                        try:r[k][label]=single.measure(tiles,coords)
                        except Exception as e:counts[k+':'+label+':'+type(e).__name__]+=1
                rows.append(r)
                if len(rows)%32==0:print(json.dumps({'processed':len(rows),'both_rail':sum(all('rail'in r[k] for k in ('active','inactive')) for r in rows)}),flush=True)
    finally:tiles.close()
    for previous in (oe,sc,base):
        for k in set(previous['tile_receipts'])&set(tiles.receipts):
            for f in ('bytes','etag','last_modified'):sp.equal(previous['tile_receipts'][k][f],tiles.receipts[k][f])
    exclusive=[r for r in rows if r['draw'] not in prev]
    out={'version':'scoped-single-transect-edge-v1','prior_scoped_sha256':SCOPED_SHA,'prior_edge_sha256':EDGE_SHA,'geometry_replayed':True,'counts':dict(counts),'tile_receipts':tiles.receipts,
         'old_family':{'rail':family(oe['rows'],False),'local_background_contrast':family(oe['rows'],True)},
         'scoped_family':{'rail':family(rows,False),'local_background_contrast':family(rows,True)},
         'new_selected_only':{'rail':family(exclusive,False),'local_background_contrast':family(exclusive,True)},
         'all_original_metrics':old.evaluate(rows),'rows':rows,
         'limits':['Same frozen scoped pair selection, no independent replication. Single transect class proxy, not measured edge use.','Primary natural shrub/grass/bare edge and companion all-open edge/built on fixed support; family intervals within each three-endpoint panel.','Local pseudo-controls screened against original rail, not roads.','2021 cover vs 2026 map; no actual operation/closure dates or ecological causality.']}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False));print(json.dumps({k:v for k,v in out.items() if k not in ('rows','tile_receipts','all_original_metrics')},allow_nan=False),flush=True)
if __name__=='__main__':main()
