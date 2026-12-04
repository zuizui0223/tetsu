#!/usr/bin/env python3
"""Global map-status scope correction on frozen 100/200 km grids.

Compute the old-to-new delta only for changed source segments. Exact original
WGS84 geodesic distance fractions for scoped flags. Reuse the original
grid clipping implementation and report residual/unassigned lengths.
No ecological outcome used, no raw source geometries exported.
"""
import argparse,collections,hashlib,json,math,pathlib,sys,zipfile
import numpy as np
from shapely.geometry import LineString
from pyproj import Geod,Transformer

SHA='4174cfda38e4083d11e0da5a2e9cce9588841b04b43e04822b5de745f3d7bd37'
CATS=('active_normal','inactive_normal','subway','tram_lightrail')
STATUS={'is_abandoned','is_disused','is_under_construction'}
GEOD=Geod(ellps='WGS84')

def prior(path):
    if hashlib.sha256(path.read_bytes()).hexdigest()!=SHA:raise ValueError('Prior audit SHA mismatch')
    with zipfile.ZipFile(path) as z:
        if z.testzip():raise ValueError('Prior audit CRC mismatch')
        n=[s for s in z.namelist() if s.endswith('canada_nrwn_exclusion_reasons.json')]
        if len(n)!=1:raise ValueError('Prior audit schema')
        return json.loads(z.read(n[0]))['global_scope_diagnostic']

def labels(r,category,flag_at):
    b={0.,1.}
    for f in r.get('rail_flags') or ():
        if isinstance(f,dict) and f.get('between') is not None:
            a,c=map(float,f['between'])
            if not 0<=a<c<=1:raise ValueError('Invalid flag interval')
            b.update((a,c))
    b=sorted(b)
    return [(a,c,category({'class':r.get('class'),'rail_flags':[{'values':sorted(flag_at(r.get('rail_flags'),(a+c)/2))}]}) or 'unassigned') for a,c in zip(b[:-1],b[1:])]

def split(g,a,b):
    coords=np.asarray(g.coords)
    az,_,length=GEOD.inv(coords[:-1,0],coords[:-1,1],coords[1:,0],coords[1:,1]);length=np.abs(length)
    cum=np.r_[0.,np.cumsum(length)];L=float(cum[-1])
    if not L>0 or not np.isfinite(cum).all():raise ValueError('Invalid geodesic length')
    def at(x):
        if x==0:return tuple(coords[0])
        if x==1:return tuple(coords[-1])
        d=x*L;i=min(len(length)-1,max(0,int(np.searchsorted(cum,d,side='right')-1)))
        q=GEOD.fwd(*coords[i],az[i],min(length[i],max(0.,d-cum[i])))
        return tuple(q[:2])
    p=[at(a)]+[tuple(v) for v,d in zip(coords,cum) if a*L<d<b*L]+[at(b)]
    h=LineString(p);m=abs(float(GEOD.geometry_length(h)))
    if not math.isclose(m,L*(b-a),abs_tol=.02,rel_tol=1e-8):raise ValueError('Split geodesic mass failure')
    return h,L*(b-a)

def rollup(delta,width):
    out=collections.defaultdict(lambda:collections.Counter())
    f=width//100000
    for (i,j),v in delta.items():
        for k,m in v.items():out[i//f,j//f][k]+=m/1000
    return [{'key':[i,j],'delta_km':{k:float(v[k]) for k in CATS}} for (i,j),v in sorted(out.items()) if any(abs(v[k])>1e-8 for k in CATS)]

def selftest():
    g=LineString([(-100.,50.),(-100.03,50.01),(-100.06,50.)]);L=abs(GEOD.geometry_length(g))
    p,m=split(g,.2,.6);assert math.isclose(m,.4*L,rel_tol=1e-9)
    assert abs(GEOD.geometry_length(p)-m)<.02
    print('Scoped WGS84 splitting test passed',flush=True)

def main():
    p=argparse.ArgumentParser()
    for k in ('helpers','rail-dir','census','audit','out'):p.add_argument('--'+k,type=pathlib.Path)
    p.add_argument('--selftest',action='store_true');a=p.parse_args();selftest()
    if a.selftest:return
    sys.path.append(str(a.helpers.resolve()))
    from build_global_Overture_physical_connector_components_v361 import validate_files
    from sample_entire_global_GERS_railkm_WGS84_v368b import stream_source_rails,seg_m,original_rail_flags_at_fraction
    from aggregate_world_rail_by_status_railstatus import category
    from aggregate_entire_world_GERS_rail_100km_200km_grid_v370 import clip_source_line_to_tiles
    old=prior(a.audit);paths=validate_files(a.rail_dir,json.loads(a.census.read_text()))
    tf=Transformer.from_crs(4326,6933,always_xy=True);inv=Transformer.from_crs(6933,4326,always_xy=True)
    qa=collections.Counter();oldlen=collections.Counter();newlen=collections.Counter();unassigned=collections.Counter()
    delta=collections.defaultdict(collections.Counter)
    def place(g,L,c,sign,phase):
        if c not in CATS:return
        try:assigned,missing,status=clip_source_line_to_tiles(g,L,tf,inv,GEOD)
        except ValueError:
            if c=='active_normal':raise
            assigned={};missing=L;status='clip_error'
        qa[phase+'_'+status]+=1
        unassigned[c]+=sign*missing/1000
        for k,m in assigned.items():delta[k][c]+=sign*m
    for r in stream_source_rails(paths):
        qa['world_rows']+=1
        if not any(isinstance(f,dict) and f.get('between') is not None and set(f.get('values') or ())&STATUS for f in r.get('rail_flags') or ()):continue
        qa['scoped_status_rows']+=1
        c=category(r) or 'unassigned';part=labels(r,category,original_rail_flags_at_fraction)
        if not any(k!=c for _,_,k in part):continue
        qa['changed_rows']+=1;g,L=seg_m(r,GEOD)
        oldlen[c]+=L/1000;place(g,L,c,-1,'old')
        # Coalesce adjacent same-status pieces before clipping, preserving vertices.
        merged=[]
        for x,y,k in part:
            if merged and merged[-1][2]==k:merged[-1]=(merged[-1][0],y,k)
            else:merged.append((x,y,k))
        for x,y,k in merged:
            h,m=split(g,x,y)
            newlen[k]+=m/1000;place(h,m,k,1,'new')
    if qa['world_rows']!=2054855 or qa['scoped_status_rows']!=24920 or qa['changed_rows']!=278:raise ValueError('Prior source census changed')
    for k,v in old['changed_row_old_km'].items():
        if not math.isclose(oldlen[k],v,abs_tol=1e-6):raise ValueError('Prior old length mismatch')
    for k,v in old['changed_row_point_partition_km'].items():
        if not math.isclose(newlen[k],v,abs_tol=1e-6):raise ValueError('Prior partition mismatch')
    totals={k:newlen[k]-oldlen[k] for k in CATS}
    grids={str(w):rollup(delta,w) for w in (100000,200000)}
    mapped={k:sum(r['delta_km'][k] for r in grids['100000']) for k in CATS}
    residual={k:totals[k]-mapped[k]-unassigned[k] for k in CATS}
    if max(map(abs,residual.values()))>.1:raise ValueError('Changed-grid residual exceeds 100m')
    out={'version':'global-scoped-status-grid-delta-v1','source_audit_sha256':SHA,'qa':dict(qa),'original_to_scoped_total_delta_km':totals,'mapped_delta_km':mapped,'unassigned_delta_km':dict(unassigned),'clipping_residual_km':residual,'grids':grids,'limits':['Same frozen map, only status scope changed. Not actual train operations.','Bridge/tunnel/covered flags not removed in macro grid.','Old/new original clipping may differ by small chord approximation; residual reported.','Grid deltas not boundary-crossing counts or an ecology model.']}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False));print(json.dumps({k:v for k,v in out.items() if k!='grids'}|{'affected_cells':{k:len(v) for k,v in grids.items()}},allow_nan=False),flush=True)
if __name__=='__main__':main()
