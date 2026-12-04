#!/usr/bin/env python3
"""Compare official NRWN, historical geometry and frozen Overture.
Use official directory links; if federal source is inaccessible, independent
Ontario/New Brunswick published exports are a partial-coverage pilot only.
No missing source interpreted as absent rail; no coordinate snapping.
"""
import argparse,collections,hashlib,io,json,pathlib,re,sys,urllib.parse,zipfile
import numpy as np
import shapefile
from pyproj import CRS,Transformer
from shapely.geometry import shape
from shapely.ops import transform,nearest_points
from shapely.strtree import STRtree
from audit_nrwn_directory import discover,ROOT,PROVINCES
from audit_denmark_canada_rail_history import fetch
from audit_canada_historical_map_concordance import scan,nearest,counts,orientation
from audit_canada_historical_control_support import historic_control_rows,control_candidates
from audit_canada_modern_rail_support import historical,modern,select,summarize,block
from audit_canada_abandonment_geometry import retrieve,read
from analyze_canada_abandonment_glcfcs30d import prior,equal,check_source_document

EXPECTED_FEDERAL=('ab','bc','mb','nb','nl','ns','nt','on','qc','sk','yt')
PILOTS={'on':'https://ws.gisetl.lrc.gov.on.ca/fmedatadownload/Packages/ORWNTRK.zip',
        'nb':'https://gnb.socrata.com/api/geospatial/v8y5-3vbg?method=export&format=Shapefile'}
def province(u):
    # Determine province from explicit code tokens, never geography guessed
    # from a name fragment. Unknown package naming stops national inference.
    q=urllib.parse.unquote(u[len(ROOT):]).lower()
    a=set(re.split(r'[^a-z0-9]+',q))&set(PROVINCES)
    return next(iter(a)) if len(a)==1 else None
def packages(inv):
    by=collections.defaultdict(list)
    for u in inv.get('explicit_shapefile_archives',[]):
        p=province(u)
        if p:by[p].append(u)
    chosen={}
    for p,ls in by.items():
        # Deterministic preference for English / bilingual over French.
        eng=[u for u in ls if re.search(r'(^|[/_.-])(en|eng|english)([/_.-]|$)',u.lower())]
        both=[u for u in ls if re.search(r'(^|[/_.-])(bilingual|enfr|bil)([/_.-]|$)',u.lower())]
        # Do not silently choose between versions or unknown package scopes.
        opts=eng or both or ls
        if len(opts)==1:chosen[p]=opts[0]
    return chosen,dict(by)
def parse(raw,province,mode):
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        if z.testzip() is not None:raise ValueError('ZIP CRC failed')
        fs={n.lower():n for n in z.namelist() if not n.startswith('__MACOSX/')}
        layers=[n[:-4] for n in fs if n.endswith('.shp') and all(n[:-4]+e in fs for e in ('.shx','.dbf','.prj'))]
        # Federal package: only explicitly named track layer. Ontario's
        # published track-only archive may use ORWNTRK; NB export may be
        # generic, but it is the official published single layer.
        track=[s for s in layers if re.search(r'(track|trk|voie)',pathlib.PurePosixPath(s).name)]
        if not track and mode=='provincial' and len(layers)==1:track=layers
        if len(track)!=1:raise ValueError('Track layer not uniquely identified: '+str(layers)[:300])
        s=track[0];parts={e:z.read(fs[s+'.'+e]) for e in ('shp','shx','prj','dbf')}
        encs=['utf-8','cp1252','latin-1']
        if s+'.cpg' in fs:
            c=z.read(fs[s+'.cpg']).decode('ascii',errors='replace').strip()
            encs=[{'65001':'utf-8','1252':'cp1252'}.get(c,c)]+encs
        for enc in encs:
            try:
                rd=shapefile.Reader(shp=io.BytesIO(parts['shp']),shx=io.BytesIO(parts['shx']),dbf=io.BytesIO(parts['dbf']),encoding=enc)
                rows=list(rd.iterShapeRecords());fields=[f[0] for f in rd.fields[1:]];break
            except (UnicodeError,LookupError):continue
        else:raise ValueError('DBF decode failed')
        crs=CRS.from_wkt(parts['prj'].decode('utf-8-sig',errors='replace'))
        tf=Transformer.from_crs(crs,3347,always_xy=True)
        gs=[];bad=0;types=collections.Counter();attr=collections.defaultdict(collections.Counter)
        for r in rows:
            try:
                g=shape(r.shape.__geo_interface__);types[g.geom_type]+=1
                if g.is_empty or not g.is_valid or g.geom_type not in ('LineString','MultiLineString'):raise ValueError('bad')
                g=transform(tf.transform,g)
                if g.is_empty or not g.is_valid or g.length<=0:raise ValueError('bad')
            except Exception:bad+=1;continue
            gs.append(g)
            for f,v in zip(fields,r.record):
                # Aggregate class/status only; do not export operator names
                # or presume attribute values indicate active service.
                if re.search(r'(class|status|statut|trclass|trkclass|tracktype)',f,re.I):
                    attr[f][str(v)[:80]]+=1
        if not gs or bad>max(5,.01*len(rows)):raise ValueError('Invalid geometry census')
        return gs,{'layer':pathlib.PurePosixPath(s).name,'source_rows':len(rows),'valid_lines':len(gs),'invalid':bad,'geometry_types':dict(types),'fields':fields,'categorical_counts':{k:dict(v.most_common(30)) for k,v in attr.items()},'crs':crs.to_string(),'member_sha256':{k:hashlib.sha256(v).hexdigest() for k,v in parts.items()}}

def intake():
    try:inv=discover()
    except Exception as e:inv={'status':'blocked','reason':str(e)[:200]}
    chosen,by=packages(inv);sources={};geoms=[]
    if inv.get('status')=='shapefile_inventory_found' and tuple(sorted(chosen))!=EXPECTED_FEDERAL:raise ValueError('Published eleven-package English inventory changed or ambiguous')
    for p,u in sorted(chosen.items()):
        try:
            raw,rc=fetch(u,100_000_000);g,qa=parse(raw,p,'federal')
            geoms.extend(g);sources[p]={'status':'retrieved','url':u,'receipt':rc,'qa':qa,'mode':'federal'}
        except Exception as e:sources[p]={'status':'blocked','url':u,'reason':str(e)[:300]}
    # If federal packages cannot be retrieved, use the two directly
    # published provincial datasets as a distinct partial coverage pilot.
    if not geoms:
        for p,u in PILOTS.items():
            try:
                raw,rc=fetch(u,100_000_000);g,qa=parse(raw,p,'provincial')
                geoms.extend(g);sources[p]={'status':'retrieved','url':u,'receipt':rc,'qa':qa,'mode':'provincial'}
            except Exception as e:sources[p]={'status':'blocked','url':u,'reason':str(e)[:300]}
    return geoms,{'directory_status':inv.get('status'),'zip_links':inv.get('all_zip_links',[]),'province_inventory':by,'chosen_federal':chosen,'sources':sources,
                  'retrieved_provinces':sorted(k for k,v in sources.items() if v['status']=='retrieved'),
                  'expected_federal_packages':list(EXPECTED_FEDERAL),'not_listed_provinces':['pe','nu'],'all_11_listed_federal_packages_retrieved':all(sources.get(k,{}).get('status')=='retrieved' and sources[k].get('mode')=='federal' for k in EXPECTED_FEDERAL)}

def compare_points(pts,official,by,kind,groups=None):
    nt=STRtree(official);og=by[kind];ot=STRtree(og)
    a=[];b=[];c=[];parallel=[];joint=collections.Counter();dist_when_one=[];supports={}
    for p in pts:
        i,d=nearest(nt,official,p);j,e=nearest(ot,og,p)
        a.append(d);b.append(e)
        if i is not None and j is not None:
            q=nearest_points(p,official[i])[1];r=nearest_points(p,og[j])[1]
            v=q.distance(r);c.append(v)
            angle=orientation(official[i],og[j],q,r)
            if angle is not None:parallel.append(angle)
            if d<=250 and e<=250 and v<=30 and angle is not None and angle<=15:dist_when_one.append(min(d,e))
        for th in (10,20,30,50,80,120,250,500,1000):
            x=d is not None and d<=th;y=e is not None and e<=th
            joint[(th,'both' if x and y else 'official_only' if x else 'overture_only' if y else 'neither')]+=1
    out={'n':len(pts),'official_distance':counts(a),'overture_distance':counts(b),'joint_counts':{str(th):{k:joint[th,k] for k in ('both','official_only','overture_only','neither')} for th in (10,20,30,50,80,120,250,500,1000)},
         'both_nearest_within1000':len(c),'nearest_projected_point_separation_m_quantiles':np.quantile(c,[.25,.5,.75]).tolist() if c else None,
         'direction_estimable':len(parallel),'parallel_le15':sum(x<=15 for x in parallel),
         'near_both_parallel_and_projection_within30m':len(dist_when_one)}
    if groups:
        ix=0;grows=[]
        for g in groups:
            n=len(g['points']);grows.append((g['block'],a[ix:ix+n],b[ix:ix+n]));ix+=n
        assert ix==len(pts)
        out['all_sites_official_within']={str(th):{'groups':sum(all(v is not None and v<=th for v in x) for k,x,y in grows),'blocks':len({k for k,x,y in grows if all(v is not None and v<=th for v in x)})} for th in (10,20,30,50,80,120,250)}
    return out

def main():
    p=argparse.ArgumentParser()
    for k in ('helpers','rail-dir','census','prior','out'):p.add_argument('--'+k,type=pathlib.Path)
    p.add_argument('--source-only',action='store_true');a=p.parse_args()
    official,qa=intake()
    out={'version':'canada-nrwn-third-map-v1','source_audit':qa,'limits':['No assertion of true route identity or location error. NRWN all track classes, Overture normal and inactive categories have different coverage/semantics.','Official archives may be incomplete or provincial-only; counts are matches in retrieved geometry, not national absences.','No biological, imagery or recovery outcome. No raw geometry exported.']}
    print(json.dumps({'source_audit':qa},ensure_ascii=False),flush=True)
    if official and not a.source_only:
        sys.path.append(str(a.helpers.resolve()))
        from build_global_Overture_physical_connector_components_v361 import validate_files
        check_source_document();old=prior(a.prior);raw,rc=retrieve();hist,hqa=read(raw);cases=historical(hist)
        paths=validate_files(a.rail_dir,json.loads(a.census.read_text()));act,ina,mqa=modern(paths,cases)
        stage,chosen,trace=select(cases,act,ina);pre=summarize(stage,chosen);equal(json.loads(json.dumps(pre)),old['geometry_support'])
        good,other,hq=historic_control_rows(raw);cand,cqa=control_candidates(good,other,chosen)
        if len(cand)!=10207:raise ValueError('Original candidates changed')
        cp=[p for r in chosen for p in r['points']];by,ma=scan(paths,cand+cp)
        ctr=compare_points(cand,official,by,'normal');ca=compare_points(cp,official,by,'inactive',chosen)
        if ctr['overture_distance']['within_m']['80']!=315 or ca['overture_distance']['within_m']['80']!=14:raise ValueError('Prior concordance failed replay')
        out.update(status='compared',geometry_replay=pre,controls=ctr,fixed_case_sites=ca,modern_census=ma)
    else:out['status']='source_only' if official else 'source_blocked'
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False,ensure_ascii=False));print(json.dumps(out,ensure_ascii=False,allow_nan=False),flush=True)
if __name__=='__main__':main()
