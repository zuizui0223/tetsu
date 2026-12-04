#!/usr/bin/env python3
"""Paired railway WorldCover sensitivity to point-scoped map attributes.
Frozen original 8192 random inactive-category length draws; retain all original
geometric thresholds. Replay old selection and old aggregate output. No biology.
"""
import argparse,collections,hashlib,json,math,pathlib,random,sys,zipfile
import numpy as np
from scipy.stats import t
from pyproj import Geod,Transformer
from shapely import wkb
from shapely.strtree import STRtree
from aggregate_scoped_rail_status_grid_delta import split
SHA='6b2369db014fab2a2dcab48172282f19b0fb48dfd53990e30cb66f04934e211c'
CATS=('active_normal','inactive_normal')
BAD={'is_bridge','is_tunnel','is_covered'}
STATUS={'is_abandoned','is_disused','is_under_construction'}
METRICS=('built','grass','tree')
def load(p):
    if hashlib.sha256(p.read_bytes()).hexdigest()!=SHA:raise ValueError('Previous ZIP SHA mismatch')
    with zipfile.ZipFile(p) as z:
        if z.testzip():raise ValueError('Previous CRC failure')
        n=[s for s in z.namelist() if s.endswith('local_worldcover.json')]
        if len(n)!=1:raise ValueError('Previous artifact schema')
        j=json.loads(z.read(n[0]))
    if j['version']!='railstatus-local-worldcover-2021-v1' or len(j['pairs'])!=126:raise ValueError('Old frame changed')
    return j
def equal(a,b):
    if isinstance(a,dict):
        if set(a)!=set(b):raise ValueError('Replay dictionary keys changed')
        for k in a:equal(a[k],b[k])
    elif isinstance(a,(list,tuple)):
        if len(a)!=len(b):raise ValueError('Replay list size changed')
        for x,y in zip(a,b):equal(x,y)
    elif isinstance(a,(float,int)) and not isinstance(a,bool):
        if not math.isclose(a,b,abs_tol=1e-8,rel_tol=1e-10):raise ValueError('Numerical replay mismatch')
    elif a!=b:raise ValueError('Replay metadata changed')
def point_cat(row,flags,a):
    c=a.category({'class':row.get('class'),'rail_flags':[{'values':sorted(flags)}]})
    return c if c in CATS and not flags&BAD else 'other'
def whole_cat(r,a):
    c=a.category(r)
    whole=any(isinstance(f,dict) and set(f.get('values') or ())&a.INACTIVE_STATUS and (f.get('between') is None or list(f['between'])==[0,1]) for f in r.get('rail_flags') or ())
    return c if a.surface(r) and (c==a.ACTIVE or (c==a.INACTIVE and whole)) else 'other'
def split_labels(r,g,a):
    # Only surface/status rules matter for this local eligibility.
    b={0.,1.}
    for f in r.get('rail_flags') or ():
        if not isinstance(f,dict) or not set(f.get('values') or ())&(BAD|STATUS):continue
        z=f.get('between')
        if z is not None:
            x,y=map(float,z)
            if not 0<=x<y<=1:raise ValueError('Invalid source scope')
            b.update((x,y))
    b=sorted(b);parts=[]
    for x,y in zip(b[:-1],b[1:]):
        c=point_cat(r,a.original_rail_flags_at_fraction(r.get('rail_flags'),(x+y)/2),a)
        if parts and parts[-1][2]==c:parts[-1]=(parts[-1][0],y,c)
        else:parts.append((x,y,c))
    if len(parts)==1:return [(parts[0][2],g)]
    return [(c,split(g,x,y)[0]) for x,y,c in parts]
def draw_both(paths,total,a,cover):
    geod=Geod(ellps='WGS84');rng=random.Random(cover.SEED)
    targets=sorted((rng.random()*total,j) for j in range(cover.DRAWS))
    old=[];new=[];k=0;acc=0.;seen=0
    for r in a.stream_source_rails(paths):
        seen+=1
        if a.category(r)!=a.INACTIVE:continue
        g,L=a.seg_m(r,geod)
        while k<len(targets) and targets[k][0]<acc+L:
            t,j=targets[k];f=(t-acc)/L;x,y=a.true_WGS84_geodesic_at(g,f,geod)
            flags=a.original_rail_flags_at_fraction(r.get('rail_flags'),f)
            base={'draw':j,'lon':x,'lat':y}
            old.append(dict(base,eligible_surface=a.surface(r) and bool(flags&a.INACTIVE_STATUS)))
            new.append(dict(base,eligible_surface=point_cat(r,flags,a)==a.INACTIVE))
            k+=1
        acc+=L
    if seen!=2054855 or k!=cover.DRAWS or abs(acc-total)>.05:raise ValueError('Draw replay failed')
    return [sorted(v,key=lambda r:r['draw']) for v in (old,new)]
def local_both(paths,os,ns,a):
    wins=[];oldids=set();newids=set()
    for o,n in zip(os,ns):
        if o['draw']!=n['draw']:raise ValueError('Draw order mismatch')
        ow,nw=a.window(o),a.window(n)
        if ow is not None:oldids.add(o['draw'])
        if nw is not None:newids.add(n['draw'])
        if ow is not None or nw is not None:wins.append((o['draw'],ow if ow is not None else nw))
    tree=STRtree([g for i,g in wins]);ol={i:[] for i in oldids};nl={i:[] for i in newids};background={i:[] for i in newids}
    qa=collections.Counter()
    for r in a.stream_source_rails(paths):
        qa['rows']+=1;g=wkb.loads(bytes(r['geometry']))
        if g.geom_type!='LineString' or g.is_empty:raise ValueError('Invalid source geometry')
        if g.bounds[2]-g.bounds[0]>180:qa['dateline_segments_skipped']+=1;continue
        ix=tree.query(g,predicate='intersects')
        if not len(ix):continue
        cat=whole_cat(r,a);parts=None
        for j in ix:
            i,win=wins[int(j)];clipped=g.intersection(win)
            if clipped.is_empty:continue
            if i in ol:ol[i].append((cat,clipped))
            if i in nl:
                # Preserve all original railway geometry for the background
                # exclusion mask; status splitting is only for pair selection.
                background[i].append((cat,clipped))
                if parts is None:parts=split_labels(r,g,a)
                for c,h in parts:
                    if not h.intersects(win):continue
                    q=h.intersection(win)
                    if not q.is_empty:nl[i].append((c,q))
    if qa['rows']!=2054855:raise ValueError('Incomplete global scan')
    return ol,nl,background,dict(qa),len(oldids),len(newids)
def select(sites,local,a,cover):
    pairs=[];qa=collections.Counter()
    for s in sites:
        if a.window(s) is None:qa['no_surface_or_geographic_window']+=1;continue
        p,reason=a.pair(s,local.get(s['draw'],[]));qa[reason]+=1
        if p is not None:pairs.append(p)
    tf=Transformer.from_crs(4326,6933,always_xy=True);geod=Geod(ellps='WGS84')
    selected=[];seen=set()
    for p in pairs:
        k=a.source_coarse_cell(*p['inactive'],tf,100000)
        if k is None or k in seen:continue
        if any(min(abs(geod.inv(*u,*v)[2]) for u in (p['active'],p['inactive']) for v in (q['active'],q['inactive']))<1000 for q in selected):continue
        seen.add(k);selected.append(dict(p,block100=k))
    return selected[:cover.CAP],dict(qa),len(selected)
def complete(r):return all(r[s]['status']=='complete' for s in ('active','inactive'))
def val(r,k):
    return (r['active']['near']['fractions'][k]-r['active']['background']['fractions'][k])-(r['inactive']['near']['fractions'][k]-r['inactive']['background']['fractions'][k])
def family(rows):
    by=collections.defaultdict(list)
    for r in rows:
        if complete(r):by[tuple(r['block1000'])].append([val(r,k) for k in METRICS])
    G=len(by);n=sum(map(len,by.values()))
    if n<50 or G<20:return {'status':'insufficient','n':n,'blocks':G}
    X=np.array([np.mean(v,axis=0) for v in by.values()]);mu=X.mean(0);se=X.std(0,ddof=1)/math.sqrt(G)
    def est(crit):return {k:{'estimate':float(mu[i]),'interval':[float(mu[i]-crit*se[i]),float(mu[i]+crit*se[i])]} for i,k in enumerate(METRICS)}
    return {'status':'estimated','n':n,'blocks':G,'pointwise':est(t.ppf(.975,G-1)),'family95_three':est(t.ppf(1-.05/6,G-1))}
def selftest(a):
    from shapely.geometry import LineString
    g=LineString([(0,40),(.1,40)])
    r={'class':'standard_gauge','rail_flags':[{'values':['is_bridge'],'between':[.2,.3]}]}
    x=split_labels(r,g,a)
    assert [c for c,_ in x]==['active_normal','other','active_normal']
    assert whole_cat(r,a)=='other'
    print('Point-scope pairing synthetic tests passed',flush=True)
def main():
    p=argparse.ArgumentParser()
    for k in ('helpers','rail-dir','census','status','previous','out'):p.add_argument('--'+k,type=pathlib.Path)
    p.add_argument('--selftest',action='store_true');p.add_argument('--geometry-only',action='store_true');args=p.parse_args()
    sys.path.append(str(args.helpers.resolve()))
    import audit_world_railstatus_local_pair_support as a
    import analyze_world_railstatus_local_worldcover as cover
    selftest(a)
    if args.selftest:return
    old=load(args.previous);equal(cover.evaluate(old['pairs']),old['primary'])
    status=json.loads(args.status.read_text());paths=a.validate_files(args.rail_dir,json.loads(args.census.read_text()))
    lengths,cq=a.census(paths,status);os,ns=draw_both(paths,lengths[a.INACTIVE],a,cover)
    ol,nl,bg,lq,no,nn=local_both(paths,os,ns,a)
    op,oq,ot=select(os,ol,a,cover);npairs,nq,nt=select(ns,nl,a,cover)
    if len(op)!=126 or {p['draw'] for p in op}!={r['draw'] for r in old['pairs']} or oq!=old['geometry']['pair_reasons'] or ot!=old['geometry']['n_spatially_separated']:raise ValueError('Old 126-pair selection failed replay')
    prev={r['draw']:r for r in old['pairs']};omap={r['draw']:r for r in op};nmap={r['draw']:r for r in npairs}
    for r in op:
        q=prev[r['draw']]
        equal(list(r['block100']),q['block100']);equal(round(r['distance_m'],1),q['separation_m'])
    geod=Geod(ellps='WGS84');same=set(omap)&set(nmap)
    unchanged={i for i in same if abs(geod.inv(*omap[i]['active'],*nmap[i]['active'])[2])<.001}
    pre={'draws':cover.DRAWS,'old_windows':no,'scoped_windows':nn,'old_pair_reasons':oq,'scoped_pair_reasons':nq,'old_selected':len(op),'scoped_selected':len(npairs),'old_spatially_separated':ot,'scoped_spatially_separated':nt,'shared_draw_ids':len(same),'unchanged_centers':len(unchanged),'shared_draw_changed_active_center':len(same-unchanged),'new_draw_ids':len(set(nmap)-set(omap)),'removed_draw_ids':len(set(omap)-set(nmap)),'scoped_blocks':len({tuple(k//10 for k in p['block100']) for p in npairs})}
    print(json.dumps({'geometry_preflight':pre},allow_nan=False),flush=True)
    out={'version':'point-scoped-paired-worldcover-v1','previous_sha':SHA,'prior_geometry_replayed':True,'prior_aggregate_replayed':True,'geometry':pre,'old_family':family(old['pairs']),
         'limits':['Same original inactive-category length draws and original pairing thresholds, not new independent sample; point-scope correction changes eligibility and nearest active counterpart.','Nonsurface parts are still competing geometry within 350m, as in original conservative isolation design.','2021 land cover vs 2026 mapped status; not actual rail operation, temporal change or species response.','Primary built-center disk-minus-background contrast, grass/tree companion family; no causal inference.','No coordinates or raw rasters exported.']}
    if not args.geometry_only and len(npairs)>=50 and pre['scoped_blocks']>=20:
        import rasterio
        tiles=cover.Tiles();rows=[]
        try:
            with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN='EMPTY_DIR',GDAL_HTTP_TIMEOUT='45',GDAL_HTTP_MAX_RETRY='1',CPL_VSIL_CURL_ALLOWED_EXTENSIONS='.tif'):
                for p in npairs:
                    i=p['draw'];r={'draw':i,'block1000':[k//10 for k in p['block100']]}
                    # Remeasure every selected site; no coordinate shifts based on imagery.
                    for k in ('active','inactive'):
                        try:r[k]=cover.site(tiles,p[k],bg[i])
                        except Exception as e:r[k]={'status':'source_or_geometry_error','error_type':type(e).__name__}
                    rows.append(r)
                    if len(rows)%32==0:print(json.dumps({'pairs_processed':len(rows),'complete':sum(map(complete,rows))}),flush=True)
        finally:tiles.close()
        for k in set(old['tile_receipts'])&set(tiles.receipts):
            for a0 in ('bytes','etag','last_modified'):equal(old['tile_receipts'][k][a0],tiles.receipts[k][a0])
        # Exact unchanged-center replay is expected, allowing tiny pixel/chord
        # numerical differences only; compare paired outcome shifts separately.
        maps={r['draw']:r for r in rows}
        common=[i for i in unchanged if complete(prev[i]) and complete(maps[i])]
        diff={k:max((abs(val(maps[i],k)-val(prev[i],k)) for i in common),default=None) for k in METRICS}
        out.update(status='analyzed',scoped_family=family(rows),scoped_all_classes=cover.evaluate(rows),tile_receipts=tiles.receipts,rows=rows,unchanged_complete_pairs=len(common),unchanged_center_max_abs_contrast_difference=diff,
                   old_common_centers=family([prev[i] for i in common]),scoped_common_centers=family([maps[i] for i in common]))
    else:out['status']='geometry_only' if args.geometry_only else 'insufficient_geometry'
    args.out.parent.mkdir(parents=True,exist_ok=True);args.out.write_text(json.dumps(out,indent=2,allow_nan=False));print(json.dumps({k:v for k,v in out.items() if k not in ('rows','tile_receipts','scoped_all_classes')},allow_nan=False),flush=True)
if __name__=='__main__':main()
