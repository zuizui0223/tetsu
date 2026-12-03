#!/usr/bin/env python3
"""Outcome-blind candidate historical/modern common-alignment controls.
These are NOT verified continuously operating railway lines. Compare only
after chronology/operation validation or explicitly as a map-alignment contrast.
No raw routes, coordinates or pixel outcomes exported.
"""
import argparse,collections,hashlib,io,json,math,pathlib,sys,zipfile
import shapefile
from pyproj import CRS,Transformer
from shapely import wkb
from shapely.geometry import box,shape
from shapely.ops import transform
from shapely.strtree import STRtree
from audit_canada_abandonment_geometry import retrieve,read
from audit_canada_modern_rail_support import historical,modern,select,summarize,block,INV,PROJ,key
from analyze_canada_abandonment_glcfcs30d import prior,equal,check_source_document
from audit_denmark_canada_rail_history import year

# New control design, fixed before any new control imagery.
MIN_DISTANCE=5000.;MAX_DISTANCE=50000.;STEP=1000.;MATCH_SEP=1000.
MIN_GROUPS=25;MIN_BLOCKS=8
def zero_or_blank(v):
    return v is None or str(v).strip() in ('','0','0.0')

def historic_control_rows(raw):
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        if z.testzip():raise ValueError('Source ZIP CRC failure')
        fs={n.lower():n for n in z.namelist()};db=[n for n in fs if n.endswith('hr_rails_new.dbf')]
        if len(db)!=1:raise ValueError('Historic layer missing')
        stem=db[0][:-4];parts={e:z.read(fs[stem+'.'+e]) for e in ('shp','shx','dbf','prj')}
    rd=shapefile.Reader(shp=io.BytesIO(parts['shp']),shx=io.BytesIO(parts['shx']),dbf=io.BytesIO(parts['dbf']),encoding='utf-8')
    if len(rd)!=3050:raise ValueError('Original census changed')
    tf=Transformer.from_crs(CRS.from_wkt(parts['prj'].decode('utf-8-sig')),3347,always_xy=True)
    good=[];other=[];qa=collections.Counter()
    for rec in rd.iterShapeRecords():
        v=rec.record.as_dict();a,b=v['CNSTRCTD'],v['ABNDND']
        yy=year(a);qa['abndnd_zero_or_blank']+=int(zero_or_blank(b))
        qa['abndnd_explicit_unknown_or_questionable']+=int(str(b).strip() in ('-99','-98','-99.0','-98.0'))
        try:
            g=shape(rec.shape.__geo_interface__)
            if g.is_empty or not g.is_valid or g.geom_type not in ('LineString','MultiLineString'):raise ValueError('invalid')
            g=transform(tf.transform,g)
            if g.is_empty or not g.is_valid or not math.isfinite(g.length) or g.length<=0:raise ValueError('invalid projected')
        except Exception:qa['invalid_geometry']+=1;continue
        if yy is not None and yy<=1985 and zero_or_blank(b):
            good.append(g);qa['constructed_by1985_no_recorded_abandonment']+=1
        else:other.append(g)
    if not good or not other:raise ValueError('No candidate historical controls')
    return good,other,dict(qa)

def control_candidates(good,other,cases):
    points=[p for r in cases for p in r['points']]
    ct=STRtree(points);ot=STRtree(other);blocks={r['block'] for r in cases};out=[];qa=collections.Counter()
    for g in good:
        for line in (list(g.geoms) if g.geom_type=='MultiLineString' else [g]):
            L=line.length;n=max(1,math.ceil(L/STEP))
            for i in range(n):
                p=line.interpolate((i+.5)*L/n);qa['historic_sample_points']+=1
                if block(p) not in blocks:continue
                near=ct.query(p,predicate='dwithin',distance=MAX_DISTANCE)
                if not len(near):continue
                if len(ct.query(p,predicate='dwithin',distance=MIN_DISTANCE)):continue
                qa['same_block_near_case_points']+=1
                if len(ot.query(p,predicate='dwithin',distance=500)):continue
                out.append(p)
    # Do not duplicate near-identical sampled coordinates.
    unique={key(round(p.x,3),round(p.y,3)):p for p in out}
    qa['historic_candidates_after_other_line_screen']=len(unique)
    return [unique[k] for k in sorted(unique)],dict(qa)

def modern_control_filter(paths,candidates):
    from sample_entire_global_GERS_railkm_WGS84_v368b import stream_source_rails
    from aggregate_world_rail_by_status_railstatus import category,flags_of
    # Fixed windows large enough to cover 500m around the candidate points.
    windows=[]
    for p in candidates:
        x,y=INV.transform(p.x,p.y)
        if not -179<x<179 or not 35<y<75:raise ValueError('Candidate outside supported window domain')
        windows.append(box(x-.1,y-.1,x+.1,y+.1))
    if not windows:return [],{'status':'no_candidates'}
    tree=STRtree(windows)
    region=box(min(g.bounds[0] for g in windows),min(g.bounds[1] for g in windows),max(g.bounds[2] for g in windows),max(g.bounds[3] for g in windows))
    normal=[];other=[];qa=collections.Counter()
    for r in stream_source_rails(paths):
        qa['world_rows']+=1;g=wkb.loads(bytes(r['geometry']))
        if g.is_empty or g.geom_type!='LineString':raise ValueError('Invalid original map geometry')
        if g.bounds[2]-g.bounds[0]>180 or not g.intersects(region) or not len(tree.query(g,predicate='intersects')):continue
        q=transform(PROJ.transform,g)
        if q.is_empty or not q.is_valid:raise ValueError('Projected map geometry invalid')
        if category(r)=='active_normal' and not (flags_of(r)&{'is_bridge','is_tunnel','is_covered'}):
            normal.append(q);qa['mapped_normal_no_inactive_flags']+=1
        else:
            other.append(q);qa['mapped_other_or_uncertain']+=1
    if qa['world_rows']!=2054855 or not normal:raise ValueError('Map scan incomplete')
    at=STRtree(normal);ot=STRtree(other);eligible=[]
    for p in candidates:
        if not len(at.query(p,predicate='dwithin',distance=80)):continue
        qa['historical_modern_alignment_80m']+=1
        if len(ot.query(p,predicate='dwithin',distance=500)):continue
        eligible.append(p)
    qa['eligible_control_centers']=len(eligible)
    return eligible,dict(qa)

def match(cases,controls):
    if not controls:return [],{'no_controls':len(cases)}
    tree=STRtree(controls);used=[];pairs=[];qa=collections.Counter()
    # Fixed historical-case order inherited from previous geometry screen.
    for r in cases:
        choices=[]
        for p in r['points']:
            ix=[int(i) for i in tree.query(p,predicate='dwithin',distance=MAX_DISTANCE)]
            ix=[i for i in ix if block(controls[i])==r['block'] and p.distance(controls[i])>=MIN_DISTANCE and all(controls[i].distance(q)>=MATCH_SEP for q in used)]
            ix.sort(key=lambda i:(p.distance(controls[i]),key(round(controls[i].x,3),round(controls[i].y,3))))
            choices.append(ix)
        if any(not v for v in choices):qa['no_available_control_for_some_site']+=1;continue
        # Deterministically choose controls starting with the most constrained
        # case site; search for the first full feasible group; no use of outcomes.
        order=sorted(range(len(choices)),key=lambda j:(len(choices[j]),j));solution={}
        def search(k):
            if k==len(order):return True
            j=order[k]
            for i in choices[j]:
                p=controls[i]
                if any(p.distance(controls[c])<MATCH_SEP for c in solution.values()):continue
                solution[j]=i
                if search(k+1):return True
                solution.pop(j)
            return False
        if not search(0):qa['within_group_separation_failure']+=1;continue
        pp=[controls[solution[j]] for j in range(len(choices))]
        used.extend(pp);pairs.append((r,pp));qa['matched_groups']+=1
    return pairs,dict(qa)

def selftest():
    from shapely.geometry import Point
    assert zero_or_blank(0) and not zero_or_blank(-99) and not zero_or_blank(-98)
    # No inference is based on date sentinels.
    assert MIN_DISTANCE<MAX_DISTANCE
    print('Control date sentinel tests passed',flush=True)

def main():
    p=argparse.ArgumentParser()
    for k in ('helpers','rail-dir','census','prior','out'):p.add_argument('--'+k,type=pathlib.Path)
    p.add_argument('--selftest',action='store_true');a=p.parse_args();selftest()
    if a.selftest:return
    sys.path.append(str(a.helpers.resolve()))
    from build_global_Overture_physical_connector_components_v361 import validate_files
    check_source_document();old=prior(a.prior);raw,receipt=retrieve();hist,hqa=read(raw);cases=historical(hist)
    paths=validate_files(a.rail_dir,json.loads(a.census.read_text()));act,ina,mqa=modern(paths,cases)
    stage,chosen,trace=select(cases,act,ina);pre=summarize(stage,chosen);equal(json.loads(json.dumps(pre)),old['geometry_support'])
    good,other,qa=historic_control_rows(raw)
    cand,cqa=control_candidates(good,other,chosen);controls,mqa2=modern_control_filter(paths,cand);pairs,pqa=match(chosen,controls)
    dist=[p.distance(q)/1000 for r,pp in pairs for p,q in zip(r['points'],pp)];nb=len({r['block'] for r,pp in pairs})
    out={'version':'canada-historical-modern-control-preflight-v1','prior_case_support':pre,'historical_control_audit':qa,'control_candidate_audit':cqa,'modern_control_audit':mqa2,'matching':pqa,
         'matched_groups':len(pairs),'matched_blocks':nb,'matched_site_pairs':len(dist),'matched_year_counts':dict(sorted(collections.Counter(r['year'] for r,pp in pairs).items())),
         'distance_km_quantiles':[float(x) for x in __import__('numpy').quantile(dist,[0,.25,.5,.75,1])] if dist else None,
         'provisional_gate_25_8':len(pairs)>=MIN_GROUPS and nb>=MIN_BLOCKS,
         'limits':['Construction <=1985 and zero/blank ABNDND not proof of continuous operations. Unknown/questionable sentinels excluded; zero/blank only no recorded date.','Modern normal category means no inactive flags, not verified train service.','Geometry-only matching same block 5–50km, 1km control separation, no replacement; no baseline cover or pretrend comparison yet.','Current map selection conditions on future status. No causal estimate, satellite outcome, raw geometry or sensitive records.']}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False));print(json.dumps(out,allow_nan=False),flush=True)
if __name__=='__main__':main()
