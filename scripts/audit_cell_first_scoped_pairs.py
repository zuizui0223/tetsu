#!/usr/bin/env python3
"""Outcome-blind cell-first sampling of scoped surface railway pairs.
All 369 frozen macro cells are attempted; no ecological or imagery values
used in selection. Draw 64 inactive-surface length points per cell and keep
the first two eligible spatially separated pairs in fixed draw order.
"""
import argparse,collections,hashlib,json,math,pathlib,random,sys
from shapely import wkb
from shapely.geometry import box
from shapely.strtree import STRtree
from pyproj import Geod,Transformer
import analyze_scoped_paired_worldcover as sp
CELL_SHA='9aecc49b0d26d4e346fb41d2265d9b09dd6f39d6172cac13a6f46332f7222683'
N_DRAWS=64
CAP_PER_CELL=2
SEED='tetsu-cell-first-scoped-pair-20261206-v1'
ORIGIN=(-17400000,-7400000)
W=200000
GEOD=Geod(ellps='WGS84')
FWD=Transformer.from_crs(4326,6933,always_xy=True)
INV=Transformer.from_crs(6933,4326,always_xy=True)
MIN_CELLS=50;MIN_BLOCKS=20

def read_cells(p):
    b=p.read_bytes()
    if hashlib.sha256(b).hexdigest()!=CELL_SHA:raise ValueError('Frozen cell SHA mismatch')
    j=json.loads(b)
    if j['epsg']!=6933 or tuple(j['grid_origin_m'])!=ORIGIN or j['grid_width_m']!=W:raise ValueError('Wrong original grid')
    rr={tuple(r['key']):r for r in j['rows']}
    if len(rr)!=369 or len({(r['continent'],tuple(r['block'])) for r in rr.values()})!=45:raise ValueError('Frozen cell support mismatch')
    return rr
def gblock(r):return (r['continent'],tuple(r['block']))
def frame(k):
    x,y=[o+i*W for o,i in zip(ORIGIN,k)]
    l,b=INV.transform(x,y);r,t=INV.transform(x+W,y+W)
    if not all(math.isfinite(v) for v in (l,b,r,t)) or not -180<l<r<180 or not -90<b<t<90:raise ValueError('Invalid cell bounds')
    # All original search windows in this cell must be inside this envelope.
    # Retain the existing latitude/dateline point gates separately.
    dy=.071;maxlat=min(75.071,max(abs(b),abs(t))+dy)
    dx=dy/math.cos(math.radians(maxlat))
    return box(l,b,r,t),box(max(-180,l-dx),max(-90,b-dy),min(180,r+dx),min(90,t+dy))
def lines(g):
    if g.geom_type=='LineString':
        if not g.is_empty and g.length>0:yield g
    elif hasattr(g,'geoms'):
        for h in g.geoms:yield from lines(h)
def scan(paths,cells,a):
    keys=sorted(cells);bounds=[frame(k) for k in keys];tree=STRtree([b for _,b in bounds])
    local={k:[] for k in keys};qa=collections.Counter()
    for r in a.stream_source_rails(paths):
        qa['world_rows']+=1
        g=wkb.loads(bytes(r['geometry']))
        if g.is_empty or g.geom_type!='LineString':raise ValueError('Invalid source rail geometry')
        if g.bounds[2]-g.bounds[0]>180:qa['dateline_skipped']+=1;continue
        ix=tree.query(g,predicate='intersects')
        if not len(ix):continue
        if g.length<=0:qa['zero_planar_length_in_frame']+=1;continue
        parts=sp.split_labels(r,g,a)
        qa['rows_intersecting_cell_envelopes']+=1
        item=(g,parts)
        for i in ix:local[keys[int(i)]].append(item)
    if qa['world_rows']!=2054855:raise ValueError('Incomplete world source')
    return local,dict(qa)

def sample_points(k,local,a):
    core,envelope=frame(k);pieces=[];lengths=[]
    for g,parts in local:
        for c,h in parts:
            if c!=a.INACTIVE or not h.intersects(core):continue
            for q in lines(h.intersection(core)):
                L=abs(float(GEOD.geometry_length(q)))
                if not math.isfinite(L):raise ValueError('Invalid clipped length')
                if L>0:pieces.append(q);lengths.append(L)
    total=math.fsum(lengths)
    if total<=0:return [],0.
    # Clipped WGS84 chord approximation at the cell boundary, length weighted.
    cum=[];v=0.
    for L in lengths:v+=L;cum.append(v)
    import bisect
    rng=random.Random(hashlib.sha256((SEED+'|'+','.join(map(str,k))).encode()).hexdigest())
    out=[]
    for j in range(N_DRAWS):
        t=rng.random()*cum[-1];i=min(len(cum)-1,bisect.bisect_right(cum,t));lo=cum[i-1] if i else 0.
        lon,lat=a.true_WGS84_geodesic_at(pieces[i],min(1.,max(0.,(t-lo)/lengths[i])),GEOD)
        out.append({'draw':j,'lon':lon,'lat':lat,'eligible_surface':True})
    return out,total/1000.

def same_cell(p,k,a):
    return a.source_coarse_cell(*p,FWD,W)==k

def pick(k,local,a,cover,keep_background=False):
    # Source line order is deterministic. Select first two separated pairs;
    # nevertheless count all 64 reasons, without outcome-based substitution.
    draws,km=sample_points(k,local,a);qa=collections.Counter();chosen=[]
    if not draws:return chosen,{'inactive_surface_km':km,'draws':0,'reasons':{'no_mapped_inactive_surface':1},'eligible_pairs':0}
    tr=STRtree([g for g,_ in local]);_,envelope=frame(k)
    for s in draws:
        if not same_cell((s['lon'],s['lat']),k,a):qa['draw_outside_cell']+=1;continue
        win=a.window(s)
        if win is None:qa['no_surface_or_geographic_window']+=1;continue
        if not envelope.covers(win):raise ValueError('Incomplete local envelope')
        cand=[];bg=[]
        for j in sorted(map(int,tr.query(win,predicate='intersects'))):
            g,parts=local[j];raw=g.intersection(win)
            if raw.is_empty:continue
            if keep_background:bg.append(('all',raw))
            for c,h in parts:
                if not h.intersects(win):continue
                q=h.intersection(win)
                if not q.is_empty:cand.append((c,q))
        p,reason=a.pair(s,cand)
        if p is None:qa[reason]+=1;continue
        if not same_cell(p['active'],k,a):qa['nearest_active_outside_cell']+=1;continue
        qa['eligible']+=1
        if len(chosen)>=CAP_PER_CELL:continue
        if any(min(abs(GEOD.inv(*u,*v)[2]) for u in (p['active'],p['inactive']) for v in (q['active'],q['inactive']))<1000. for q in chosen):qa['eligible_but_overlap_with_selected']+=1;continue
        chosen.append(dict(p,background=bg))
    return chosen,{'inactive_surface_km':km,'draws':len(draws),'reasons':dict(qa),'eligible_pairs':qa['eligible']}
def support(cellrows,countfield):
    rr=[r for r in cellrows if r[countfield]>0]
    bc=collections.Counter(gblock(r) for r in rr);good={b for b,n in bc.items() if n>=2}
    n=sum(bc[b] for b in good)
    return {'cells':len(rr),'blocks':len(bc),'cells_in_blocks_ge2':n,'blocks_ge2':len(good),'continent_cells':dict(collections.Counter(r['continent'] for r in rr)),
      'gate_50_20':n>=MIN_CELLS and len(good)>=MIN_BLOCKS}
def selftest(a,cover):
    from shapely.geometry import LineString
    # Geometry-independent test of fixed block gate and original grid logic.
    k=(60,60);core,env=frame(k);p=core.centroid
    assert same_cell((p.x,p.y),k,a) and env.covers(core)
    sp.selftest(a)
    assert not support([{'continent':'X','block':[0,0],'selected_pairs':2}],'selected_pairs')['gate_50_20']
    print('Fixed cell, source scope and block-support synthetic tests passed',flush=True)

def main():
    p=argparse.ArgumentParser()
    for k in ('helpers','rail-dir','census','cells','out'):p.add_argument('--'+k,type=pathlib.Path)
    p.add_argument('--selftest',action='store_true')
    p.add_argument('--measure',action='store_true')
    p.add_argument('--expected-geometry',type=pathlib.Path)
    args=p.parse_args();sys.path.append(str(args.helpers.resolve()))
    import audit_world_railstatus_local_pair_support as a
    import analyze_world_railstatus_local_worldcover as cover
    selftest(a,cover)
    if args.selftest:return
    cells=read_cells(args.cells);paths=a.validate_files(args.rail_dir,json.loads(args.census.read_text()))
    local,qa=scan(paths,cells,a);print(json.dumps({'source_scan':qa},allow_nan=False),flush=True)
    rows=[];selected=[]
    for n,k in enumerate(sorted(cells),1):
        meta=cells[k];chosen,info=pick(k,local.pop(k),a,cover,args.measure)
        # Also prevent inter-cell overlap; selected order is fixed by cell key.
        kept=[]
        for pair in chosen:
            if any(min(abs(GEOD.inv(*u,*v)[2]) for u in (pair['active'],pair['inactive']) for v in (q['active'],q['inactive']))<1000. for q in selected):continue
            pair['key']=list(k);kept.append(pair);selected.append(pair)
        rows.append(dict(meta,**info,selected_pairs=len(kept),selected=[{'draw':r['draw'],'separation_m':round(r['distance_m'],3)} for r in kept]))
        if n%40==0:print(json.dumps({'cells_processed':n,'selected_pairs':len(selected)}),flush=True)
    out={'version':'cell-first-scoped-pair-v1','seed':SEED,'draws_per_cell':N_DRAWS,'cap_per_cell':CAP_PER_CELL,'cell_sha256':CELL_SHA,'source_scan':qa,'geometry':{'cells_attempted':len(rows),'cells_with_inactive_surface':sum(r['inactive_surface_km']>0 for r in rows),'cells_with_eligible_draw':sum(r['eligible_pairs']>0 for r in rows),'draws':sum(r['draws'] for r in rows),'selected_pairs':len(selected),'cells_one_pair':sum(r['selected_pairs']==1 for r in rows),'cells_two_pairs':sum(r['selected_pairs']==2 for r in rows),'support':support(rows,'selected_pairs')},'cell_rows':rows,
         'limits':['Fixed height-selected 369-cell frame, not worldwide length probability sample.','New random points conditional on each cell mapped inactive surface length, clipped WGS84 chord approximation.','Original closest counterpart and distance/isolation rules; both endpoints must lie in the same cell. 64 draws and max 2 pairs per cell, no raster-based selection.','Original map geometry retained in background exclusion. Map labels not verified actual service or closure. No raw coordinates or ecological outcomes in geometry stage.']}
    print(json.dumps({'geometry':out['geometry']},allow_nan=False),flush=True)
    if args.expected_geometry:
        prev=json.loads(args.expected_geometry.read_text())
        sp.equal(out['geometry'],prev['geometry']);sp.equal(rows,prev['cell_rows']);sp.equal(qa,prev['source_scan'])
    if args.measure and not args.expected_geometry:raise ValueError('Measurement requires authenticated frozen geometry preflight')
    if args.measure and out['geometry']['support']['gate_50_20']:
        import rasterio
        tiles=cover.Tiles();measured=[]
        try:
            with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN='EMPTY_DIR',GDAL_HTTP_TIMEOUT='45',GDAL_HTTP_MAX_RETRY='1',CPL_VSIL_CURL_ALLOWED_EXTENSIONS='.tif'):
                for r in selected:
                    row={'key':r['key'],'draw':r['draw']}
                    for s in ('active','inactive'):
                        try:row[s]=cover.site(tiles,r[s],r['background'])
                        except Exception as e:row[s]={'status':'source_or_geometry_error','error_type':type(e).__name__}
                    measured.append(row)
                    if len(measured)%32==0:print(json.dumps({'measured_attempts':len(measured),'complete':sum(map(sp.complete,measured))}),flush=True)
        finally:tiles.close()
        by=collections.Counter(tuple(r['key']) for r in measured if sp.complete(r))
        valid=[dict(r,complete_pairs=by[tuple(r['key'])]) for r in rows]
        out.update(status='measured',measurement_rows=measured,tile_receipts=tiles.receipts,complete_pairs=sum(by.values()),measurement_support=support(valid,'complete_pairs'),cells_two_complete_pairs=sum(v==2 for v in by.values()))
    else:out['status']='geometry_only' if not args.measure else 'insufficient_geometry'
    args.out.parent.mkdir(parents=True,exist_ok=True);args.out.write_text(json.dumps(out,indent=2,allow_nan=False));print(json.dumps({k:v for k,v in out.items() if k not in ('cell_rows','measurement_rows','tile_receipts')},allow_nan=False),flush=True)
if __name__=='__main__':main()
