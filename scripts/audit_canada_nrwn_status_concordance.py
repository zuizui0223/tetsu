#!/usr/bin/env python3
"""Source-pinned, status-stratified Canadian map concordance, no ecological fit.
Historical->NRWN uses original fixed points, without threshold relaxation.
Independent direction: length-proxy-weighted draws on NRWN geometry, then
query nearest Overture categories. This estimates map concordance, not true
coverage, positional error, operating history, or missing ecology.
"""
import argparse,collections,hashlib,io,json,math,pathlib,re,sys,zipfile
import numpy as np
import shapefile
from pyproj import CRS,Transformer
from shapely.geometry import shape
from shapely.ops import transform,nearest_points
from shapely.strtree import STRtree
from audit_canada_nrwn_third_map import EXPECTED_FEDERAL, compare_points
from audit_denmark_canada_rail_history import fetch
from audit_canada_historical_map_concordance import scan,nearest,counts,orientation
from audit_canada_historical_control_support import historic_control_rows,control_candidates
from audit_canada_modern_rail_support import historical,modern,select,summarize,block,INV
from audit_canada_abandonment_geometry import retrieve,read
from analyze_canada_abandonment_glcfcs30d import prior,equal,check_source_document

THIRD_SHA='a62f542822286e39cc1f360066312ef596976dc6e22d260d5fb018fe7e1fa9f9'
N=1024
SEED=20261204
EXPECTED_STATUS={'Operational':63954,'Discontinued':767,'Unknown':41,'Under Construction':30}
def load_previous(p):
    if hashlib.sha256(p.read_bytes()).hexdigest()!=THIRD_SHA:raise ValueError('Prior third-map artifact bytes changed')
    with zipfile.ZipFile(p) as z:
        if z.testzip():raise ValueError('Prior ZIP CRC failed')
        ns=[n for n in z.namelist() if n.endswith('canada_nrwn_third_map.json')]
        if len(ns)!=1:raise ValueError('Prior third-map archive schema')
        j=json.loads(z.read(ns[0]))
    if j['status']!='compared' or not j['source_audit']['all_11_listed_federal_packages_retrieved']:raise ValueError('Original federal support incomplete')
    return j

def parse(raw,src,p):
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        if z.testzip():raise ValueError('ZIP CRC failure')
        fs={n.lower():n for n in z.namelist() if not n.startswith('__MACOSX/')}
        layers=[n[:-4] for n in fs if n.endswith('.shp') and all(n[:-4]+e in fs for e in ('.shx','.dbf','.prj'))]
        track=[s for s in layers if re.search(r'(track|trk|voie)',pathlib.PurePosixPath(s).name)]
        if len(track)!=1:raise ValueError('Ambiguous track layer')
        s=track[0];parts={e:z.read(fs[s+'.'+e]) for e in ('shp','shx','prj','dbf')}
        if {k:hashlib.sha256(v).hexdigest() for k,v in parts.items()}!=src['qa']['member_sha256']:raise ValueError('Prior member SHA failed')
        encs=['utf-8','cp1252','latin-1']
        if s+'.cpg' in fs:
            c=z.read(fs[s+'.cpg']).decode('ascii',errors='replace').strip();encs=[{'65001':'utf-8','1252':'cp1252'}.get(c,c)]+encs
        for enc in encs:
            try:
                rd=shapefile.Reader(shp=io.BytesIO(parts['shp']),shx=io.BytesIO(parts['shx']),dbf=io.BytesIO(parts['dbf']),encoding=enc)
                rows=list(rd.iterShapeRecords());break
            except (UnicodeError,LookupError):continue
        else:raise ValueError('DBF decode failed')
    crs=CRS.from_wkt(parts['prj'].decode('utf-8-sig',errors='replace'));tf=Transformer.from_crs(crs,3347,always_xy=True)
    out=[]
    for r in rows:
        d=r.record.as_dict();g=transform(tf.transform,shape(r.shape.__geo_interface__))
        if g.is_empty or not g.is_valid or g.geom_type not in ('LineString','MultiLineString') or g.length<=0:raise ValueError('Prior zero-invalid geometry failed replay')
        out.append({'geometry':g,'province':p,'status':d['STATUS'],'class':d['TRACKCLASS'],'accuracy_raw':str(d['GEOACCURA']),'geo_revision_raw':str(d['GEOREVDATE']),'attr_revision_raw':str(d['ATTREVDATE'])})
    if len(out)!=src['qa']['valid_lines']:raise ValueError('Prior row census failed')
    return out
def intake(old):
    out=[]
    for p in EXPECTED_FEDERAL:
        s=old['source_audit']['sources'][p];raw,rc=fetch(s['url'],100_000_000)
        if rc['sha256']!=s['receipt']['sha256']:raise ValueError('Official archive drift: '+p)
        out.extend(parse(raw,s,p))
    status=collections.Counter(r['status'] for r in out)
    if len(out)!=64792 or dict(status)!=EXPECTED_STATUS:raise ValueError('Prior status census failed replay: '+repr(status))
    return out

def sets(rows):
    return {'all':rows,'operational':[r for r in rows if r['status']=='Operational'],
      'operational_main':[r for r in rows if r['status']=='Operational' and r['class']=='Main'],
      'operational_other_nonferry':[r for r in rows if r['status']=='Operational' and r['class'] not in ('Main','Ferry Route')],
      'discontinued':[r for r in rows if r['status']=='Discontinued'],
      'discontinued_main':[r for r in rows if r['status']=='Discontinued' and r['class']=='Main'],
      'discontinued_other_nonferry':[r for r in rows if r['status']=='Discontinued' and r['class'] not in ('Main','Ferry Route')]}
def raw_year(v):
    # Raw year-like metadata, not operating dates; preserve invalid values as unknown.
    m=re.match(r'^((?:18|19|20)\d{2})(?:[-/]|\d{4}$|$)',v)
    return m.group(1) if m and 1800<=int(m.group(1))<=2026 else 'not_valid_year'
def inventory(ss):
    out={}
    for k,rr in ss.items():
        a=collections.Counter();geo=collections.Counter();att=collections.Counter()
        for r in rr:
            km=r['geometry'].length/1000
            a[r['accuracy_raw']]+=km;geo[raw_year(r['geo_revision_raw'])]+=km;att[raw_year(r['attr_revision_raw'])]+=km
        out[k]={'rows':len(rr),'length_km_projected_proxy':sum(r['geometry'].length/1000 for r in rr),
                'raw_GEOACCURA_top_20_by_km':dict(a.most_common(20)),'geometry_revision_yearlike_km':dict(sorted(geo.items())),
                'attribute_revision_yearlike_km':dict(sorted(att.items()))}
    return out
def distances(pts,rr):
    gs=[r['geometry'] for r in rr]
    if not gs:return {'n':len(pts),'status':'no_source_rows'}
    t=STRtree(gs);return counts([nearest(t,gs,p)[1] for p in pts])
def draw(rr,rng):
    if not rr:return []
    g=[r['geometry'] for r in rr];length=np.array([v.length for v in g]);c=np.cumsum(length)
    u=rng.random(N)*c[-1];ix=np.searchsorted(c,u,side='right')
    draws=[]
    for n,i in enumerate(ix):
        d=float(u[n]-(c[i-1] if i else 0.))
        p=g[int(i)].interpolate(d)
        lon,lat=INV.transform(p.x,p.y)
        if not -179<lon<179 or not 35<lat<75:raise ValueError('Sample beyond geographic window')
        draws.append((p,g[int(i)],rr[int(i)]['province']))
    return draws

def reverse(draws,by):
    if not draws:return {'status':'no_source_rows'}
    trees={k:STRtree(v) for k,v in by.items()}
    allg=by['normal']+by['inactive']+by['other'];allt=STRtree(allg)
    out={}
    for k,gs in [('all',allg),*by.items()]:
        t=allt if k=='all' else trees[k]
        vals=[];par=[]
        for p,g,province in draws:
            i,d=nearest(t,gs,p);vals.append(d)
            if i is not None and d<=80:
                q=nearest_points(p,gs[i])[1];angle=orientation(g,gs[i],p,q)
                par.append(angle)
        out[k]={'distance':counts(vals),'within80_direction_estimable':sum(a is not None for a in par),'within80_parallel_le15':sum(a is not None and a<=15 for a in par)}
    return {'status':'estimated_map_concordance','n':len(draws),'province_draw_counts':dict(collections.Counter(p for _,_,p in draws)),
            'spatial_blocks':len({block(p) for p,_,_ in draws}),'comparisons':out}

def selftest():
    from shapely.geometry import LineString
    g=LineString([(0,0),(1000,0)])
    a=sets([{'geometry':g,'status':'Discontinued','class':'Main'}])
    assert len(a['discontinued_main'])==1 and not a['operational_main']
    assert raw_year('2020-01-01')=='2020' and raw_year('-99')=='not_valid_year'
    print('Status and revision field synthetic tests passed',flush=True)

def main():
    p=argparse.ArgumentParser()
    for k in ('helpers','rail-dir','census','prior','third','out'):p.add_argument('--'+k,type=pathlib.Path)
    p.add_argument('--selftest',action='store_true');a=p.parse_args();selftest()
    if a.selftest:return
    old=load_previous(a.third);rr=intake(old);ss=sets(rr);inv=inventory(ss)
    print(json.dumps({'source_census':{k:{'rows':v['rows'],'length_km_projected_proxy':v['length_km_projected_proxy']} for k,v in inv.items()}},allow_nan=False),flush=True)
    sys.path.append(str(a.helpers.resolve()))
    from build_global_Overture_physical_connector_components_v361 import validate_files
    check_source_document();priorgeo=prior(a.prior);raw,rc=retrieve();hist,hqa=read(raw);cases=historical(hist)
    paths=validate_files(a.rail_dir,json.loads(a.census.read_text()));act,ina,mqa=modern(paths,cases)
    stage,chosen,trace=select(cases,act,ina);pre=summarize(stage,chosen);equal(json.loads(json.dumps(pre)),priorgeo['geometry_support'])
    good,other,hq=historic_control_rows(raw);cand,cqa=control_candidates(good,other,chosen)
    cp=[p for r in chosen for p in r['points']]
    if len(cand)!=10207 or len(cp)!=162:raise ValueError('Original points changed')
    historic={'controls':{k:distances(cand,v) for k,v in ss.items()},'cases':{k:distances(cp,v) for k,v in ss.items()}}
    for k,prev in [('controls','controls'),('cases','fixed_case_sites')]:
        equal(historic[k]['all'],old[prev]['official_distance'])
    rng=np.random.default_rng(SEED)
    panels=('operational_main','operational_other_nonferry','discontinued_main','discontinued_other_nonferry')
    ds={k:draw(ss[k],rng) for k in panels}
    by,ma=scan(paths,cand+cp+[p for v in ds.values() for p,g,prov in v])
    # Added windows must not change the original nearest distances within CAP.
    for pts,kind,key in [(cand,'normal','controls'),(cp,'inactive','fixed_case_sites')]:
        gs=by[kind];t=STRtree(gs);equal(counts([nearest(t,gs,p)[1] for p in pts]),old[key]['overture_distance'])
    out={'version':'canada-nrwn-status-concordance-v1','source_replayed':True,'third_sha256':THIRD_SHA,'source_inventory':inv,'historical_points':historic,
         'nrwn_to_overture':{k:reverse(v,by) for k,v in ds.items()},'modern_census':ma,'sample_n_per_panel':N,'seed':SEED,
         'limits':['Official status labels and Overture flags differ in time and meaning; no actual train frequency or continued operation inferred.','NRWN sampling uses projected segment length, not deduplicated corridor km or independent events; comparisons are conditional finite-source Monte Carlo estimates.','Matching by nearest distance and local direction is not identity. Missing matches can reflect geometry, scope, or real change.','Source revision dates and GEOACCURA values retained as raw field diagnostics, not certified errors or closure dates.','New diagnostic, no imagery or ecological outcomes, no threshold rescue or raw locations exported.']}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False));print(json.dumps(out,allow_nan=False),flush=True)
if __name__=='__main__':main()
