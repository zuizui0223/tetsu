#!/usr/bin/env python3
"""Outcome-blind Canadian historical rail geometry/calendar support.
ABNDND is a candidate historical date field, NOT verified last train.
Same-year proximity components are proxies, NOT independent legal events.
No imagery read, no raw coordinates or geometries exported.
"""
import argparse,collections,hashlib,io,json,math,pathlib,urllib.parse,zipfile
import numpy as np
import shapefile
from pyproj import CRS,Transformer
from shapely.geometry import shape
from shapely.ops import transform,unary_union,linemerge
from shapely.strtree import STRtree
from audit_denmark_canada_rail_history import CANADA,PID,fetch,year,epochs
SHA='4e547f28978565b7e649b2c829dad688cc9e9313937232fd77356025c252b351'
MD5='c487c383cae7fdf4d6d1e7e6073277df'
EQ=Transformer.from_crs(3347,6933,always_xy=True)
def retrieve():
    url=CANADA+"/api/datasets/:persistentId/versions/2.0?"+urllib.parse.urlencode({"persistentId":PID})
    data,receipt=fetch(url,4_000_000);j=json.loads(data);v=j.get("data",{})
    if j.get('status')!='OK' or v.get('versionNumber')!=2 or v.get('versionMinorNumber')!=0:raise ValueError('Wrong original version')
    f=[x for x in v.get('files',[]) if x.get('dataFile',{}).get('filename','').lower()=='hr_rails_new.zip']
    if len(f)!=1 or f[0].get('restricted') or f[0]['dataFile'].get('restricted'):raise ValueError('Original public file unavailable')
    df=f[0]['dataFile'];raw,rc=fetch(CANADA+'/api/access/datafile/'+str(df['id']),5_000_000)
    if hashlib.sha256(raw).hexdigest()!=SHA or hashlib.md5(raw).hexdigest()!=MD5 or df.get('checksum',{}).get('value')!=MD5:raise ValueError('Source bytes drift')
    return raw,rc
def components(g,y,dist):
    tree=STRtree(g);parent=list(range(len(g)))
    def root(i):
        while parent[i]!=i:
            parent[i]=parent[parent[i]];i=parent[i]
        return i
    for i,v in enumerate(g):
        for j in tree.query(v,predicate='dwithin',distance=dist):
            j=int(j)
            if j<=i or y[j]!=y[i]:continue
            a,b=root(i),root(j)
            if a!=b:parent[b]=a
    by=collections.defaultdict(list)
    for i in range(len(g)):by[root(i)].append(i)
    return list(by.values())
def read(raw):
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        if z.testzip():raise ValueError('Bad ZIP CRC')
        files={n.lower():n for n in z.namelist()}
        db=[n for n in files if n.endswith('hr_rails_new.dbf')]
        if len(db)!=1:raise ValueError('Wrong original layer')
        stem=db[0][:-4]
        r={e:z.read(files[stem+'.'+e]) for e in ('shp','shx','dbf','prj')}
    rd=shapefile.Reader(shp=io.BytesIO(r['shp']),shx=io.BytesIO(r['shx']),dbf=io.BytesIO(r['dbf']),encoding='utf-8')
    if len(rd)!=3050 or not {'CNSTRCTD','ABNDND'}<=set(f[0] for f in rd.fields[1:]):raise ValueError('Source census changed')
    tf=Transformer.from_crs(CRS.from_wkt(r['prj'].decode('utf-8-sig')),3347,always_xy=True)
    rows=[];qa=collections.Counter()
    for rec in rd.iterShapeRecords():
        v=rec.record.as_dict();a,b=year(v['CNSTRCTD']),year(v['ABNDND'])
        qa['valid_ABNDND_year']+=int(b is not None)
        if b is not None and epochs(b):qa['raw_calendar_candidates']+=1
        try:
            g=shape(rec.shape.__geo_interface__)
            if g.is_empty or not g.is_valid or g.geom_type not in ('LineString','MultiLineString'):raise ValueError('invalid')
            g=transform(tf.transform,g)
            if g.is_empty or not g.is_valid or not math.isfinite(g.length) or g.length<=0:raise ValueError('invalid')
        except Exception:
            qa['invalid_geometry']+=1;continue
        good=a is not None and b is not None and a<=b and epochs(b)
        if good:qa['calendar_chronology_geometry_candidates']+=1
        elif b is not None and epochs(b):qa['calendar_but_chronology_failed']+=1
        rows.append((g,a,b,good))
    if qa['raw_calendar_candidates']!=137 or qa['valid_ABNDND_year']!=1227:raise ValueError('Original date-field census mismatch')
    return rows,dict(qa)
def evaluate(rows,group_distance):
    idx=[i for i,v in enumerate(rows) if v[3]]
    geom=[rows[i][0] for i in idx];ys=[rows[i][2] for i in idx]
    groups=components(geom,ys,group_distance)
    tree=STRtree([r[0] for r in rows]);out=[]
    for ids in groups:
        source_ids={idx[i] for i in ids};y=ys[ids[0]]
        g=unary_union([geom[i] for i in ids])
        if g.geom_type=='MultiLineString':g=linemerge(g)
        lines=list(g.geoms) if g.geom_type in ('MultiLineString','GeometryCollection') else [g]
        total=clean=isolated=0.;blocks=set();all_blocks=set();isolated_blocks=set()
        for line in lines:
            if line.geom_type!='LineString' or line.length<=0:continue
            L=line.length;total+=L;n=max(1,math.ceil(L/1000))
            for j in range(n):
                p=line.interpolate((j+.5)*L/n);x,z=EQ.transform(p.x,p.y);block=(math.floor(x/200000),math.floor(z/200000));all_blocks.add(block)
                other=[int(k) for k in tree.query(p,predicate='dwithin',distance=500) if int(k) not in source_ids]
                if any(rows[k][2] is None or rows[k][2]>=y or rows[k][1] is None or rows[k][1]>rows[k][2] for k in other):continue
                clean+=L/n;blocks.add(block)
                if not other:isolated+=L/n;isolated_blocks.add(block)
        out.append(dict(year=y,rows=len(ids),total=total/1000,clean=clean/1000,isolated=isolated/1000,blocks=blocks,all_blocks=all_blocks,isolated_blocks=isolated_blocks))
    def summarize(field):
        v=[q for q in out if q[field]>=5]
        bs=set().union(*(q['all_blocks'] if field=='total' else q['isolated_blocks'] if field=='isolated' else q['blocks'] for q in v)) if v else set()
        # One component can span several blocks. Count one deterministic
        # anchor per component, so long routes never inflate cluster support.
        anchors={min(q['all_blocks'] if field=='total' else q['isolated_blocks'] if field=='isolated' else q['blocks']) for q in v if (q['all_blocks'] if field=='total' else q['isolated_blocks'] if field=='isolated' else q['blocks'])}
        return {'components_ge5km':len(v),'all_touched_blocks':len(bs),'anchor_blocks':len(anchors),'sum_proxy_km':sum(q[field] for q in v),'year_counts':dict(sorted(collections.Counter(q['year'] for q in v).items())),'provisional_gate_25_components_8_anchor_blocks':len(v)>=25 and len(anchors)>=8}
    return {'same_year_proximity_m':group_distance,'candidate_components':len(out),'candidate_features':len(idx),'largest_component_feature_count':max((q['rows'] for q in out),default=0),'total_length_gate':summarize('total'),'exclude_undated_or_later_nearby_rail_500m':summarize('clean'),'exclude_all_other_historical_rail_500m':summarize('isolated')}
def selftest():
    from shapely.geometry import LineString
    g=[LineString([(0,0),(100,0)]),LineString([(110,0),(200,0)]),LineString([(0,100),(100,100)])]
    assert sorted(map(len,components(g,[1991,1991,1992],20)))==[1,2]
    assert sorted(map(len,components(g,[1991,1991,1992],0)))==[1,1,1]
    print('component tests passed',flush=True)
def main():
    p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path);p.add_argument('--selftest',action='store_true');a=p.parse_args();selftest()
    if a.selftest:return
    raw,receipt=retrieve();rows,qa=read(raw)
    result={'version':'canada-abandonment-geometry-preflight-v1','source':PID,'receipt':receipt,'qa':qa,'panels':[evaluate(rows,d) for d in (0,250,1000)],'primary':'250m same-year geometry components, 5km screened proxy, 500m competitor exclusion; 25 components and 8 anchor blocks before any ecological outcome.','limits':['ABNDND meaning, sentinel codes, actual reopening and cessation not verified.','Same-year components are geometric proxies, not independent events; approximate Canadian Lambert lengths.','Anchor blocks are one per component, not full matched biological/raster support.','Source historical network ends in 1990s, lacks later reopened or new lines; modern map and original documentation still required.','No raw source redistribution; CC BY-NC-SA 4.0; no imagery or biological data fitted.']}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(result,indent=2,allow_nan=False));print(json.dumps(result,allow_nan=False),flush=True)
if __name__=='__main__':main()
