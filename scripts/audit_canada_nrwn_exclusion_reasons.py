#!/usr/bin/env python3
"""Audit segment-wide and point-scoped rail flags before changing macro models.
Reuse authenticated NRWN draws and frozen Overture scan. Geometry diagnosis
is not actual operation validation. No new ecological outcomes or raw locations.
"""
import argparse,collections,hashlib,json,math,pathlib,sys,zipfile
import numpy as np
from shapely import wkb
from shapely.geometry import box,Point
from shapely.ops import transform,nearest_points
from shapely.strtree import STRtree
from pyproj import Geod
from audit_canada_nrwn_status_concordance import load_previous,intake,sets,draw,SEED
from audit_canada_historical_map_concordance import counts
from audit_canada_modern_rail_support import historical,modern,select,summarize,INV,PROJ
from audit_canada_historical_control_support import historic_control_rows,control_candidates
from audit_canada_abandonment_geometry import retrieve,read
from analyze_canada_abandonment_glcfcs30d import prior,equal,check_source_document

STATUS_SHA='612ab318c9648f7a5f83fd19f449f51ed3b79ecec137681313602e1b5546d51d'
PANELS=('operational_main','operational_other_nonferry','discontinued_main','discontinued_other_nonferry')
SURFACE={'is_bridge','is_tunnel','is_covered'}
INACTIVE={'is_abandoned','is_disused'}
THRESH=80.
GEOD=Geod(ellps='WGS84')
def load_status(p):
    if hashlib.sha256(p.read_bytes()).hexdigest()!=STATUS_SHA:raise ValueError('Status archive bytes changed')
    with zipfile.ZipFile(p) as z:
        if z.testzip():raise ValueError('Bad CRC')
        ns=[n for n in z.namelist() if n.endswith('canada_nrwn_status_concordance.json')]
        if len(ns)!=1:raise ValueError('Archive schema')
        j=json.loads(z.read(ns[0]))
    if not j['source_replayed']:raise ValueError('Source support incomplete')
    return j
def cat_for(cls,flags,category):
    return category({'class':cls,'rail_flags':[{'values':sorted(flags)}]}) or 'unassigned'
def local_cat(cls,flags,category):
    c=cat_for(cls,flags,category)
    if c=='active_normal' and not flags&SURFACE:return 'normal'
    if c=='inactive_normal':return 'inactive'
    return 'other'
def partition(r,category,flag_at):
    """Exact fraction weights for original scoped rail flags."""
    bounds={0.,1.}
    for f in r.get('rail_flags') or ():
        if not isinstance(f,dict):continue
        b=f.get('between')
        if b is not None:
            if len(b)!=2 or not 0<=float(b[0])<float(b[1])<=1:raise ValueError('Invalid flag interval')
            bounds.update(map(float,b))
    a=sorted(bounds);out=collections.Counter()
    for x,y in zip(a[:-1],a[1:]):
        f=flag_at(r.get('rail_flags'),(x+y)/2)
        out[cat_for(r.get('class'),f,category)]+=y-x
    if not math.isclose(sum(out.values()),1.,abs_tol=1e-10):raise ValueError('Fraction conservation failed')
    return out
def scan(paths,pts):
    from sample_entire_global_GERS_railkm_WGS84_v368b import stream_source_rails,original_rail_flags_at_fraction,seg_m
    from aggregate_world_rail_by_status_railstatus import category,flags_of
    from audit_japan_terminal_overture import wholly_inactive
    from build_global_Overture_physical_connector_components_v361 import NORMAL_CLASSES
    windows=[]
    for p in pts:
        x,y=INV.transform(p.x,p.y)
        if not -179<x<179 or not 35<y<75:raise ValueError('Outside fixed window domain')
        windows.append(box(x-.1,y-.1,x+.1,y+.1))
    tr=STRtree(windows);region=box(min(g.bounds[0] for g in windows),min(g.bounds[1] for g in windows),max(g.bounds[2] for g in windows),max(g.bounds[3] for g in windows))
    rec=[];qa=collections.Counter();changes=collections.Counter();oldlength=collections.Counter();newlength=collections.Counter()
    for r in stream_source_rails(paths):
        qa['world_rows']+=1;g=wkb.loads(bytes(r['geometry']))
        if g.is_empty or g.geom_type!='LineString':raise ValueError('Invalid source geometry')
        f=flags_of(r);c=category(r) or 'unassigned'
        # Only changed partitions require geodesic length calculation.
        # Source old/new total differences from *all* globally changed rows.
        if any(isinstance(v,dict) and v.get('between') is not None and set(v.get('values') or ())&{'is_abandoned','is_disused','is_under_construction'} for v in r.get('rail_flags') or ()):
            qa['world_rows_with_scoped_status_rule']+=1
            d=partition(r,category,original_rail_flags_at_fraction)
            if any(k!=c and w>1e-10 for k,w in d.items()):
                _,L=seg_m(r,GEOD);qa['world_rows_with_changed_category_fraction']+=1
                oldlength[c]+=L/1000
                for k,w in d.items():
                    newlength[k]+=L*w/1000
                    changes[c+' -> '+k]+=L*w/1000
        if g.bounds[2]-g.bounds[0]>180 or not g.intersects(region) or not len(tr.query(g,predicate='intersects')):continue
        h=transform(PROJ.transform,g)
        if h.is_empty or not h.is_valid or h.length<=0:raise ValueError('Invalid projected source geometry')
        if c=='active_normal' and not f&SURFACE:local='normal'
        elif wholly_inactive(r):local='inactive'
        else:local='other'
        rec.append({'geometry':h,'wgs84':g,'class':r.get('class'),'flags':f,'rules':r.get('rail_flags'),'macro':c,'local':local})
        qa['local_'+local]+=1
    if qa['world_rows']!=2054855 or not rec:raise ValueError('Incomplete global scan')
    keys=set(oldlength)|set(newlength)
    delta={k:newlength[k]-oldlength[k] for k in sorted(keys)}
    if abs(sum(delta.values()))>1e-6:raise ValueError('Global length transfer failed conservation')
    return rec,{'counts':dict(qa),'changed_row_old_km':dict(oldlength),'changed_row_point_partition_km':dict(newlength),
                'old_to_new_km':dict(changes),'global_category_net_change_km':delta,
                'note':'Global transfer only for segment categories changed by point-scoped status. Surface flags do not affect macro category. No regridding or ecology.'}

def fraction(r,q):
    # Interpolate geodesic along-source arclength on the elementary projected
    # segment containing the nearest point. Projection chord approximation.
    h=np.asarray(r['geometry'].coords);g=np.asarray(r['wgs84'].coords)
    if len(h)!=len(g) or len(h)<2:raise ValueError('Source vertex correspondence changed')
    steps=np.linalg.norm(np.diff(h,axis=0),axis=1);cum=np.r_[0.,np.cumsum(steps)]
    d=r['geometry'].project(q)
    i=min(len(steps)-1,int(np.searchsorted(cum,d,side='right')-1));i=max(i,0)
    w=0. if steps[i]==0 else float(np.clip((d-cum[i])/steps[i],0,1))
    _,_,m=GEOD.inv(g[:-1,0],g[:-1,1],g[1:,0],g[1:,1]);m=np.abs(m)
    if m.sum()<=0:raise ValueError('Zero geodesic segment length')
    return float(np.clip((m[:i].sum()+w*m[i])/m.sum(),0,1))
def point_label(r,p,category,flag_at):
    q=nearest_points(p,r['geometry'])[1]
    a=fraction(r,q);f=flag_at(r['rules'],a);c=cat_for(r['class'],f,category)
    return local_cat(r['class'],f,category),c,f
def panel(draws,rec,prev):
    from aggregate_world_rail_by_status_railstatus import category
    from sample_entire_global_GERS_railkm_WGS84_v368b import original_rail_flags_at_fraction
    from build_global_Overture_physical_connector_components_v361 import NORMAL_CLASSES
    gs=[r['geometry'] for r in rec];tree=STRtree(gs)
    local={k:[r['geometry'] for r in rec if r['local']==k] for k in ('normal','inactive','other')}
    dt={k:STRtree(v) for k,v in local.items()}
    old={k:[] for k in ('all','normal','inactive','other')}
    qa=collections.Counter();reasons=collections.Counter();nearest_class=collections.Counter();nearest_flags=collections.Counter()
    for p,g,province in draws:
        i=int(tree.nearest(p));d=p.distance(gs[i]);old['all'].append(d if d<=1000 else None)
        for k,v in local.items():
            a=p.distance(v[int(dt[k].nearest(p))]) if v else math.inf;old[k].append(a if a<=1000 else None)
        ix=[int(i) for i in tree.query(p,predicate='dwithin',distance=THRESH)]
        if not ix:qa['no_all_rail_within80']+=1;continue
        qa['any_all_rail_within80']+=1
        qset={rec[i]['local'] for i in ix};mset={rec[i]['macro'] for i in ix}
        for k in qset:qa['any_local_'+k]+=1
        for k in mset:qa['any_macro_'+k]+=1
        point=set();pmacro=set()
        for i0 in ix:
            z,c,f=point_label(rec[i0],p,category,original_rail_flags_at_fraction);point.add(z);pmacro.add(c)
        for k in point:qa['any_point_local_'+k]+=1
        for k in pmacro:qa['any_point_macro_'+k]+=1
        if 'normal' not in qset and 'normal' in point:qa['point_normal_recovered_without_old_local_normal']+=1
        if 'inactive' not in qset and 'inactive' in point:qa['point_inactive_recovered_without_old_local_inactive']+=1
        r=rec[i];z,c,f=point_label(r,p,category,original_rail_flags_at_fraction)
        nearest_class[str(r['class'])]+=1
        nearest_flags['|'.join(sorted(r['flags'])) or 'no_flags']+=1
        if r['local']!='normal':
            # Exclusive reason for nearest geometry failing old local normal;
            # only descriptive, not attribution of actual train state.
            if r['class'] not in NORMAL_CLASSES:why='non_normal_class'
            elif 'is_under_construction' in r['flags']:why='construction_flag_anywhere'
            elif r['flags']&INACTIVE:why='inactive_flag_anywhere'
            elif r['flags']&SURFACE:why='surface_flag_anywhere'
            else:why='other'
            reasons[why]+=1
            if z=='normal':reasons['of_which_point_normal']+=1
    for k,v in old.items():equal(counts(v),prev['comparisons'][k]['distance'])
    return {'n':len(draws),'replayed_distance_distributions':True,'counts':dict(qa),
            'nearest_non_normal_exclusive_reasons':dict(reasons),'nearest_class_counts':dict(nearest_class),'nearest_flag_combinations':dict(nearest_flags)}
def selftest():
    from shapely.geometry import LineString
    from aggregate_world_rail_by_status_railstatus import category
    from sample_entire_global_GERS_railkm_WGS84_v368b import original_rail_flags_at_fraction
    r={'class':'standard_gauge','rail_flags':[{'values':['is_disused'],'between':[.2,.4]}]}
    a=partition(r,category,original_rail_flags_at_fraction)
    assert math.isclose(a['inactive_normal'],.2) and math.isclose(a['active_normal'],.8)
    assert local_cat('standard_gauge',{'is_bridge'},category)=='other'
    assert cat_for('standard_gauge',{'is_bridge'},category)=='active_normal'
    print('Scoped status and surface-vs-macro synthetic tests passed',flush=True)
def main():
    p=argparse.ArgumentParser()
    for k in ('helpers','rail-dir','census','prior','third','status','out'):p.add_argument('--'+k,type=pathlib.Path)
    p.add_argument('--selftest',action='store_true');a=p.parse_args()
    sys.path.append(str(a.helpers.resolve()));selftest()
    if a.selftest:return
    from build_global_Overture_physical_connector_components_v361 import validate_files
    old=load_previous(a.third);prev=load_status(a.status);rr=intake(old);ss=sets(rr)
    rng=np.random.default_rng(SEED);ds={k:draw(ss[k],rng) for k in PANELS}
    check_source_document();priorgeo=prior(a.prior);raw,rc=retrieve();hist,hqa=read(raw);cases=historical(hist)
    paths=validate_files(a.rail_dir,json.loads(a.census.read_text()));act,ina,mqa=modern(paths,cases)
    stage,chosen,trace=select(cases,act,ina);equal(json.loads(json.dumps(summarize(stage,chosen))),priorgeo['geometry_support'])
    good,other,hq=historic_control_rows(raw);cand,cqa=control_candidates(good,other,chosen);cp=[p for r in chosen for p in r['points']]
    if len(cand)!=10207 or len(cp)!=162:raise ValueError('Original point support changed')
    rec,globaldiag=scan(paths,cand+cp+[p for v in ds.values() for p,g,prov in v])
    out={'version':'canada-nrwn-exclusion-reason-audit-v1','status_sha256':STATUS_SHA,'panels':{k:panel(v,rec,prev['nrwn_to_overture'][k]) for k,v in ds.items()},'global_scope_diagnostic':globaldiag,
         'limits':['Same fixed NRWN draws, not independent ecological evidence. Any-nearby matches can overlap categories; nearest geometry may be a different track.','Point scope is evaluated at nearest projected point with geodesic elementary-segment interpolation, an approximation. No actual operating or physical status inferred.','Global status-length partition uses documented scoped fractions of geodesic source length, not deduplicated corridor length; no change to frozen macro models or estimates.','No new imagery or biological outcomes; no raw coordinates exported.']}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False));print(json.dumps(out,allow_nan=False),flush=True)
if __name__=='__main__':main()
