#!/usr/bin/env python3
"""Canadian historical dated-corridor modern-map support. No raster outcomes.
Replays original conservative 57-component cohort before screening against
complete frozen modern Overture geometry; all non-wholly-inactive lines
potential competitors. ABNDND is a candidate date, not observed last train.
"""
import argparse,collections,hashlib,json,math,pathlib,sys,urllib.parse,io,zipfile,re
import numpy as np
from pyproj import Transformer
from shapely import wkb
from shapely.geometry import box
from shapely.ops import transform,unary_union,linemerge
from shapely.strtree import STRtree
from audit_canada_abandonment_geometry import retrieve,read,components,EQ,PID,SHA
from audit_denmark_canada_rail_history import CANADA,fetch
INV=Transformer.from_crs(3347,4326,always_xy=True)
PROJ=Transformer.from_crs(4326,3347,always_xy=True)
SEED='canada-modern-screen-v1-20261204'

def documentation():
    u=CANADA+'/api/datasets/:persistentId/versions/2.0?'+urllib.parse.urlencode({'persistentId':PID})
    raw,receipt=fetch(u,4_000_000);j=json.loads(raw);v=j.get('data',{})
    if j.get('status')!='OK' or v.get('versionNumber')!=2 or v.get('versionMinorNumber')!=0:raise ValueError('Wrong version')
    desc=[]
    for f in v.get('metadataBlocks',{}).get('citation',{}).get('fields',[]):
        if f.get('typeName') in ('dsDescription','notesText','title','otherId'):desc.append(f)
    files=[]
    for f in v.get('files',[]):
        d=f.get('dataFile',{});files.append({'name':d.get('filename'),'description':f.get('description') or d.get('description'),'size':d.get('filesize'),'restricted':bool(f.get('restricted') or d.get('restricted')),'id':d.get('id')})
    # Do not access restricted files. Small public plain text documentation
    # only; do not infer semantics from numeric IDs or file names.
    docs=[]
    for f in files:
        if f['restricted'] or not f['id'] or not re.search(r'\.(txt|csv|md|xml|html)$',str(f['name']),re.I) or not f['size'] or f['size']>1_000_000:continue
        try:
            b,rc=fetch(CANADA+'/api/access/datafile/'+str(f['id']),1_000_000)
            txt=b.decode('utf-8-sig',errors='replace')
            lines=[s.strip()[:450] for s in txt.splitlines() if re.search(r'ABNDND|abandon|cessation|last train|reopen|closed|closure',s,re.I)]
            docs.append({'name':f['name'],'receipt':rc,'relevant_lines':lines[:20]})
        except Exception as e:docs.append({'name':f['name'],'status':'blocked','error_type':type(e).__name__})
    return {'metadata_receipt':receipt,'description_fields':desc,'file_inventory':files,'public_text_documentation':docs}

def block(p):
    x,y=EQ.transform(p.x,p.y);return math.floor(x/200000),math.floor(y/200000)

def key(*v):
    return hashlib.sha256('|'.join(map(str,(SEED,*v))).encode()).hexdigest()

def historical(rows):
    idx=[i for i,v in enumerate(rows) if v[3]]
    gs=[rows[i][0] for i in idx];ys=[rows[i][2] for i in idx]
    groups=components(gs,ys,250);tree=STRtree([r[0] for r in rows]);out=[]
    for ids in groups:
        src={idx[i] for i in ids};y=ys[ids[0]]
        g=unary_union([gs[i] for i in ids])
        if g.geom_type=='MultiLineString':g=linemerge(g)
        lines=list(g.geoms) if g.geom_type in ('MultiLineString','GeometryCollection') else [g]
        pts=[]
        for line in lines:
            if line.geom_type!='LineString' or line.length<=0:continue
            L=line.length;n=max(1,math.ceil(L/1000))
            for j in range(n):
                p=line.interpolate((j+.5)*L/n)
                if any(int(k) not in src for k in tree.query(p,predicate='dwithin',distance=500)):continue
                pts.append((p,L/n))
        km=sum(w for p,w in pts)/1000
        if km>=5:out.append({'year':y,'id':key(y,*sorted(src)),'points':pts,'km':km})
    anchors={min(block(p) for p,w in r['points']) for r in out}
    if len(idx)!=136 or len(groups)!=61 or len(out)!=57 or len(anchors)!=34 or abs(sum(r['km'] for r in out)-3214.9133288423354)>1e-6:
        raise ValueError('Previous isolated geometry cohort failed replay')
    return out

def modern(paths,cases):
    from sample_entire_global_GERS_railkm_WGS84_v368b import stream_source_rails
    from audit_japan_terminal_overture import wholly_inactive
    # Geographic windows deliberately larger than 500m around each point.
    # On Canadian support, latitude <75; +/-0.10 deg is conservative.
    windows=[]
    for r in cases:
        for p,w in r['points']:
            x,y=INV.transform(p.x,p.y)
            if not -179<x<179 or not 35<y<75:raise ValueError('Point outside validated geographic window domain')
            windows.append(box(x-.10,y-.10,x+.10,y+.10))
    tree=STRtree(windows);region=box(min(g.bounds[0] for g in windows),min(g.bounds[1] for g in windows),max(g.bounds[2] for g in windows),max(g.bounds[3] for g in windows))
    active=[];inactive=[];qa=collections.Counter()
    for r in stream_source_rails(paths):
        qa['world_rows']+=1;g=wkb.loads(bytes(r['geometry']))
        if g.is_empty or g.geom_type!='LineString':raise ValueError('Original geometry invalid')
        if g.bounds[2]-g.bounds[0]>180 or not g.intersects(region):continue
        if not len(tree.query(g,predicate='intersects')):continue
        q=transform(PROJ.transform,g)
        if q.is_empty or not q.is_valid:raise ValueError('Projected geometry invalid')
        if wholly_inactive(r):inactive.append(q);qa['explicit_whole_inactive']+=1
        else:active.append(q);qa['potential_competing_rail']+=1
    if qa['world_rows']!=2054855 or not active:raise ValueError('Incomplete map scan')
    return active,inactive,dict(qa)

def select(cases,active,inactive):
    at=STRtree(active);it=STRtree(inactive)
    stage=[];chosen=[];occupied=[];trace=collections.Counter()
    for r in sorted(cases,key=lambda r:r['id']):
        good=[]
        for p,w in r['points']:
            trace['historical_km']+=w/1000
            if len(at.query(p,predicate='dwithin',distance=500)):
                trace['excluded_competing_km']+=w/1000;continue
            good.append((p,w));trace['screened_km']+=w/1000
            if len(it.query(p,predicate='dwithin',distance=80)):trace['inactive_trace80_km']+=w/1000
            else:trace['no_inactive_trace80_km']+=w/1000
        km=sum(w for p,w in good)/1000
        if km<5:continue
        stage.append(dict(r,points=good,km=km))
        b=None;pts=[]
        for p,w in sorted(good,key=lambda v:key(r['id'],round(v[0].x,3),round(v[0].y,3))):
            k=block(p)
            if b is not None and k!=b:continue
            if any(p.distance(q)<1000 for q in occupied):continue
            b=k;pts.append(p);occupied.append(p)
            if len(pts)==3:break
        if pts:chosen.append({'year':r['year'],'block':b,'points':pts,'km':km})
    return stage,chosen,dict(trace)

def summarize(stage,chosen):
    n=len(chosen);b=len({r['block'] for r in chosen})
    return {'historical_strict_components':57,'modern_screened_components_ge5km':len(stage),'modern_screened_km':sum(r['km'] for r in stage),'modern_screened_anchor_blocks':len({min(block(p) for p,w in r['points']) for r in stage}),'selected_components':n,'selected_blocks':b,'selected_sites':sum(len(r['points']) for r in chosen),'selected_year_counts':dict(sorted(collections.Counter(r['year'] for r in chosen).items())),'geometry_gate_25_8':n>=25 and b>=8}

def main():
    p=argparse.ArgumentParser();p.add_argument('--helpers',type=pathlib.Path);p.add_argument('--rail-dir',type=pathlib.Path);p.add_argument('--census',type=pathlib.Path);p.add_argument('--out',type=pathlib.Path,required=True);p.add_argument('--docs-only',action='store_true');a=p.parse_args()
    doc=documentation();out={'version':'canada-historical-modern-map-preflight-v1','source_documentation':doc,'limits':['Historical source date semantics not verified final train or removal.','Modern map is 2026, selects on future geography; absence from map not absence of operation.','57 components are geometric proxies, not independent closure events.','No satellite or biological outcomes read; no route names/coordinates/raw geometry exported.']}
    print(json.dumps({'documentation':doc},ensure_ascii=False,allow_nan=False),flush=True)
    if not a.docs_only:
        sys.path.append(str(a.helpers.resolve()))
        from build_global_Overture_physical_connector_components_v361 import validate_files
        raw,receipt=retrieve();rows,qa=read(raw);cases=historical(rows)
        out.update(source_receipt=receipt,historical_qa=qa,historical_replay=True)
        paths=validate_files(a.rail_dir,json.loads(a.census.read_text()))
        act,ina,mapqa=modern(paths,cases)
        stage,chosen,trace=select(cases,act,ina)
        out.update(map_qa=mapqa,trace_km=trace,geometry_support=summarize(stage,chosen))
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,ensure_ascii=False,allow_nan=False));print(json.dumps(out,ensure_ascii=False,allow_nan=False),flush=True)
if __name__=='__main__':main()
