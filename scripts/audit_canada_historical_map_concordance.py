#!/usr/bin/env python3
"""Positional concordance of historical Canada rail vs frozen Overture.
No assertion of same railway identity or actual displacement/error.
All original historical-control candidates retained (not conditioned on 80m);
distance censored beyond 1000m. Separate direction/reciprocal diagnostics.
No new imagery or locations exported.
"""
import argparse,collections,json,math,pathlib,sys
import numpy as np
from shapely import wkb
from shapely.geometry import box
from shapely.ops import transform,nearest_points
from shapely.strtree import STRtree
from audit_canada_historical_control_support import historic_control_rows,control_candidates
from audit_canada_modern_rail_support import historical,modern,select,summarize,block,INV,PROJ
from analyze_canada_abandonment_glcfcs30d import prior,equal,check_source_document
from audit_canada_abandonment_geometry import retrieve,read
from audit_denmark_canada_rail_history import fetch
THRESHOLDS=(10,20,30,50,80,120,250,500,1000)
CAP=1000.
def nearest(tree,gs,p):
    if not gs:return None,None
    ix=int(tree.nearest(p));d=p.distance(gs[ix])
    return (ix,d) if d<=CAP else (None,None)
def tangent(g,p):
    if g.geom_type=='MultiLineString':
        g=min(g.geoms,key=lambda v:p.distance(v))
    if g.geom_type!='LineString':return None
    d=g.project(p)
    # Use symmetric local 100m chord; endpoints with short support excluded.
    if d<50 or g.length-d<50:return None
    a,b=g.interpolate(d-50),g.interpolate(d+50)
    x,y=b.x-a.x,b.y-a.y;norm=math.hypot(x,y)
    return None if norm<50 else np.array([x/norm,y/norm])
def orientation(g,h,p,q):
    a=tangent(g,p);b=tangent(h,q)
    if a is None or b is None:return None
    return math.degrees(math.acos(np.clip(abs(a@b),0,1)))
def scan(paths,pts):
    from sample_entire_global_GERS_railkm_WGS84_v368b import stream_source_rails
    from aggregate_world_rail_by_status_railstatus import category,flags_of
    from audit_japan_terminal_overture import wholly_inactive
    windows=[]
    for p in pts:
        x,y=INV.transform(p.x,p.y)
        if not -179<x<179 or not 35<y<75:raise ValueError('Outside fixed domain')
        windows.append(box(x-.1,y-.1,x+.1,y+.1))
    tr=STRtree(windows);region=box(min(g.bounds[0] for g in windows),min(g.bounds[1] for g in windows),max(g.bounds[2] for g in windows),max(g.bounds[3] for g in windows))
    by=collections.defaultdict(list);qa=collections.Counter()
    for r in stream_source_rails(paths):
        qa['world_rows']+=1;g=wkb.loads(bytes(r['geometry']))
        if g.is_empty or g.geom_type!='LineString':raise ValueError('Invalid map line')
        if g.bounds[2]-g.bounds[0]>180 or not g.intersects(region) or not len(tr.query(g,predicate='intersects')):continue
        q=transform(PROJ.transform,g)
        if q.is_empty or not q.is_valid:raise ValueError('Invalid projected line')
        if category(r)=='active_normal' and not(flags_of(r)&{'is_bridge','is_tunnel','is_covered'}):kind='normal'
        elif wholly_inactive(r):kind='inactive'
        else:kind='other'
        by[kind].append(q);qa[kind]+=1
    if qa['world_rows']!=2054855 or not by['normal']:raise ValueError('Incomplete census')
    return by,dict(qa)
def counts(vals):
    a=np.array([v if v is not None else np.inf for v in vals]);n=len(a)
    out={'n':n,'within_m':{str(k):int((a<=k).sum()) for k in THRESHOLDS},'right_censored_over_1000m':int((a>CAP).sum())}
    finite=a[np.isfinite(a)]
    out['quantiles_m_conditional_within_1000m']=np.quantile(finite,[0,.25,.5,.75,.9,.95,1]).tolist() if len(finite) else None
    # These are point-coverage, not independent event frequencies.
    return out
def diagnose_controls(cand,good,by):
    norm=by['normal'];other=by['other']+by['inactive']
    nt,ot,ht=STRtree(norm),STRtree(other),STRtree(good)
    vals=[];angles=[];reciprocal=[];conditional=[];strict=[];block_counts=collections.defaultdict(collections.Counter)
    for p in cand:
        i,d=nearest(nt,norm,p);vals.append(d);k=block(p);block_counts[k]['n']+=1
        if d is None:continue
        for a in THRESHOLDS:block_counts[k][str(a)]+=int(d<=a)
        if d<=80 and not len(ot.query(p,predicate='dwithin',distance=500)):strict.append(d)
        if d>250:continue
        h=int(ht.nearest(p));q=nearest_points(p,norm[i])[1]
        angle=orientation(good[h],norm[i],p,q);angles.append(angle)
        # A nearby crossing or parallel different alignment can also pass.
        hh=int(ht.nearest(q));back=good[h].distance(q)
        same=hh==h and back<=250
        reciprocal.append(same)
        if same and angle is not None and angle<=15:conditional.append(d)
    result={'unconditional_nearest_normal':counts(vals),'prior_strict_control_centers':len(strict),
       'by_block_coverage':{str(a):{'blocks_with_any':sum(v[str(a)]>0 for v in block_counts.values()),'n_blocks':len(block_counts),'equal_block_mean_fraction':float(np.mean([v[str(a)]/v['n'] for v in block_counts.values()]))} for a in THRESHOLDS},
       'within250_direction_diagnostic':{'n':len(angles),'direction_estimable':sum(a is not None for a in angles),'parallel_le15':sum(a is not None and a<=15 for a in angles),'reciprocal_same_source_geometry':sum(reciprocal),'parallel_and_reciprocal':len(conditional),'distance_distribution_conditional':counts(conditional)}}
    return result
def diagnose_cases(chosen,by):
    it=STRtree(by['inactive']);normal=STRtree(by['normal']);rows=[]
    for r in chosen:
        d=[nearest(it,by['inactive'],p)[1] for p in r['points']]
        n=[nearest(normal,by['normal'],p)[1] for p in r['points']]
        rows.append((r['block'],d,n))
    return {'fixed_points_inactive':counts([d for b,v,n in rows for d in v]),
            'fixed_points_normal':counts([d for b,v,n in rows for d in n]),
            'all_three_sites_near_inactive':{str(a):{'groups':sum(all(x is not None and x<=a for x in d) for b,d,n in rows),'blocks':len({b for b,d,n in rows if all(x is not None and x<=a for x in d)})} for a in THRESHOLDS},
            'any_site_near_inactive':{str(a):sum(any(x is not None and x<=a for x in d) for b,d,n in rows) for a in THRESHOLDS}}
def nrwn_metadata():
    # Official catalog record only; no arbitrary download links followed.
    u='https://open.canada.ca/data/api/action/package_show?id=ac26807e-a1e8-49fa-87bf-451175a859b8'
    try:
        raw,rc=fetch(u,8_000_000);j=json.loads(raw)
        if j.get('success') is not True:raise ValueError('Catalog error')
        v=j['result']
        if v.get('id')!='ac26807e-a1e8-49fa-87bf-451175a859b8':raise ValueError('Wrong catalog')
        return {'status':'metadata_verified','receipt':rc,'license':v.get('license_title'),'metadata_modified':v.get('metadata_modified'),'resources':[{'name':r.get('name'),'format':r.get('format'),'url':r.get('url')} for r in v.get('resources',[])],'limits':'National Railway Network catalog only; no raw railway layer or positional accuracy yet verified.'}
    except Exception as e:return {'status':'blocked','error_type':type(e).__name__,'reason':str(e)[:250]}
def selftest():
    from shapely.geometry import LineString,Point
    g=LineString([(0,0),(1000,0)]);h=LineString([(0,12),(1000,12)])
    assert abs(orientation(g,h,Point(500,0),Point(500,12)))<1e-9
    assert counts([0,20,None])['within_m']['20']==2
    assert nearest(STRtree([h]),[h],Point(500,0))[1]==12
    print('Concordance geometry tests passed',flush=True)
def main():
    p=argparse.ArgumentParser()
    for k in ('helpers','rail-dir','census','prior','out'):p.add_argument('--'+k,type=pathlib.Path)
    p.add_argument('--selftest',action='store_true');a=p.parse_args();selftest()
    if a.selftest:return
    sys.path.append(str(a.helpers.resolve()))
    from build_global_Overture_physical_connector_components_v361 import validate_files
    check_source_document();old=prior(a.prior);raw,rc=retrieve();hist,hqa=read(raw);cases=historical(hist)
    paths=validate_files(a.rail_dir,json.loads(a.census.read_text()));act,ina,mqa=modern(paths,cases)
    stage,chosen,trace=select(cases,act,ina);pre=summarize(stage,chosen);equal(json.loads(json.dumps(pre)),old['geometry_support'])
    good,other,qa=historic_control_rows(raw);cand,cqa=control_candidates(good,other,chosen)
    if len(cand)!=10207:raise ValueError('Original candidate support changed')
    by,ma=scan(paths,cand+[p for r in chosen for p in r['points']])
    control=diagnose_controls(cand,good,by)
    if control['unconditional_nearest_normal']['within_m']['80']!=315 or control['prior_strict_control_centers']!=154:raise ValueError('Original 315/154 control screen not reproduced')
    cases_out=diagnose_cases(chosen,by)
    out={'version':'canada-historical-map-concordance-v1','geometry_replay':pre,'historic_control_audit':qa,'candidate_audit':cqa,'modern_census':ma,'controls':control,'fixed_case_points':cases_out,'official_NRWN_metadata':nrwn_metadata(),
         'limits':['Distances between two map geometries, not known true centerline errors: real route closure, relocation, missing map features, and crossing/parallel lines confounded.','Reciprocal proximity and parallel tangent are only geometric diagnostics, not proof of route identity.','Modern control candidates are historical lines with no recorded abandonment, not verified continuously operating lines.','Unmatched distance beyond 1000m is right censored; no imputation or positional correction.','No raster or biological outcomes, no raw geometry exported. The 10/20/30m thresholds are analyst-chosen diagnostics, not selection of favorable outcomes.']}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False));print(json.dumps(out,allow_nan=False),flush=True)
if __name__=='__main__':main()
