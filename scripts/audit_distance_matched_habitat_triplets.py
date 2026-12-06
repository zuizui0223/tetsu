#!/usr/bin/env python3
"""Outcome-blind distance-matched habitat turnover at two fixed distance bands.

One triplet of paired railway habitats per original macro cell: a shared
active/inactive anchor, a short-distance pair, and a long-distance pair.
Same source and original local eligibility gates, new random seed.
Distances are WGS84 straight geographic distances, NOT along-track length
or evidence of connectivity between particular named railways.
"""
import argparse,collections,hashlib,json,math,pathlib,sys,zipfile
import numpy as np
from scipy.stats import t
import audit_cell_first_scoped_pairs as cf
import analyze_scoped_paired_worldcover as sp

SEED='tetsu-distance-matched-habitat-triplets-20261206-v1'
N_DRAWS=128
BANDS=((10000.,25000.),(40000.,80000.))
MAX_RATIO=1.2
MIN_CELLS=50
MIN_BLOCKS=20
GEOD=cf.GEOD
ROLES=('anchor','short','long')
SIDES=('active','inactive')
OLD_SHA='b3cda0cd9f1d284d224d5176852f44dd305cdb84a5d9b5dbace3da5424f17d4a'

def distance_matrix(pairs,side):
    v=np.array([r[side] for r in pairs],dtype=float);n=len(v)
    if not n:return np.zeros((0,0))
    lon1=np.broadcast_to(v[:,0,None],(n,n)).ravel()
    lat1=np.broadcast_to(v[:,1,None],(n,n)).ravel()
    lon2=np.broadcast_to(v[None,:,0],(n,n)).ravel()
    lat2=np.broadcast_to(v[None,:,1],(n,n)).ravel()
    _,_,d=GEOD.inv(lon1,lat1,lon2,lat2)
    out=np.abs(d).reshape(n,n)
    if not np.isfinite(out).all():raise ValueError('Bad geographic distance')
    return out

def choice(pairs):
    # Prior cf.pick already ensures all pairs are at least 1 km apart
    # across both statuses, so candidate triplets cannot share sites.
    A=distance_matrix(pairs,'active');I=distance_matrix(pairs,'inactive')
    ratio=np.divide(np.maximum(A,I),np.minimum(A,I),out=np.full(A.shape,np.inf),where=np.minimum(A,I)>0)
    masks=[(A>=lo)&(A<=hi)&(I>=lo)&(I<=hi)&(ratio<=MAX_RATIO) for lo,hi in BANDS]
    qa={'nonoverlapping_candidate_pairs':len(pairs),
        'short_edges':int(np.triu(masks[0],1).sum()),
        'long_edges':int(np.triu(masks[1],1).sum()),
        'anchors_with_both_bands':0}
    best=None
    for i in range(len(pairs)):
        js=np.flatnonzero(masks[0][i]);ks=np.flatnonzero(masks[1][i])
        if not len(js) or not len(ks):continue
        qa['anchors_with_both_bands']+=1
        for j in js:
            for k in ks:
                if i==j or i==k or j==k:raise ValueError('Distance bands overlap')
                score=(max(ratio[i,j],ratio[i,k]),ratio[i,j]+ratio[i,k],pairs[i]['draw'],pairs[j]['draw'],pairs[k]['draw'])
                if best is None or score<best[0]:best=(score,i,int(j),int(k))
    if best is None:return None,qa
    _,i,j,k=best
    info={'draw_ids':[pairs[z]['draw'] for z in (i,j,k)],
          'short_km':[float(A[i,j]/1000),float(I[i,j]/1000)],
          'long_km':[float(A[i,k]/1000),float(I[i,k]/1000)]}
    return (dict(zip(ROLES,[pairs[z] for z in (i,j,k)])),info),qa

def collides(group,used):
    # Cross-cell separation; no replacement if collision found.
    for r in group.values():
        for q in used:
            if min(abs(GEOD.inv(*u,*v)[2]) for u in (r['active'],r['inactive']) for v in (q['active'],q['inactive']))<1000:return True
    return False

def support(rr,field):
    a=[r for r in rr if r[field]]
    return {'cells':len(a),'blocks':len({cf.gblock(r) for r in a}),
            'continent_cells':dict(collections.Counter(r['continent'] for r in a)),
            'gate_50_20':len(a)>=MIN_CELLS and len({cf.gblock(r) for r in a})>=MIN_BLOCKS}

def load_frozen(path,sha,member):
    if hashlib.sha256(path.read_bytes()).hexdigest()!=sha:raise ValueError('ZIP SHA mismatch')
    with zipfile.ZipFile(path) as z:
        if z.testzip() is not None:raise ValueError('ZIP CRC failure')
        ns=[n for n in z.namelist() if n.endswith(member)]
        if len(ns)!=1:raise ValueError('ZIP member mismatch')
        return json.loads(z.read(ns[0]))

def fractions(row,role,side,zone):
    z=row['measurements'][role][side][zone]['fractions']
    v=np.array([z[k] for k in sorted(z)],dtype=float)
    if len(v)!=11 or np.any(v<0) or abs(v.sum()-1)>1e-8:raise ValueError('Invalid cover fractions')
    return v

def outcomes(row):
    vals={}
    for leg in ('short','long'):
        for s in SIDES:
            for zone in ('near','background'):
                vals[leg,s,zone]=float(np.abs(fractions(row,'anchor',s,zone)-fractions(row,leg,s,zone)).sum()/2)
    # Primary: does the extra near vs background increase in dissimilarity
    # from short to long differ between mapped active and inactive?
    def status_contrast(leg,zone):
        return vals[leg,'active',zone]-vals[leg,'inactive',zone]
    near=status_contrast('long','near')-status_contrast('short','near')
    bg=status_contrast('long','background')-status_contrast('short','background')
    return {'primary_adjusted_turnover_difference':near-bg,
            'near_turnover_difference':near,
            'background_turnover_difference':bg,
            'profile':{'|'.join(k):v for k,v in vals.items()}}

def estimate(rows):
    use=[r for r in rows if r['complete']]
    ss=support(use,'complete')
    if not ss['gate_50_20']:return {'status':'insufficient_measurement_support','support':ss}
    by=collections.defaultdict(list);profiles=collections.defaultdict(list)
    names=('primary_adjusted_turnover_difference','near_turnover_difference','background_turnover_difference')
    for r in use:
        x=outcomes(r);k=cf.gblock(r)
        by[k].append([x[n] for n in names]);profiles[k].append(x['profile'])
    x=np.array([np.mean(v,axis=0) for v in by.values()]);G=len(x);mu=x.mean(0);se=x.std(0,ddof=1)/math.sqrt(G)
    crit=t.ppf(1-.05/6,G-1)
    return {'status':'estimated','support':ss,'family95_three':{n:{'estimate':float(mu[i]),'interval95':[float(mu[i]-crit*se[i]),float(mu[i]+crit*se[i])]} for i,n in enumerate(names)},
            'descriptive_profile':{k:float(np.mean([np.mean([r[k] for r in v]) for v in profiles.values()])) for k in next(iter(profiles.values()))[0]},
            'leave_one_block_out':{n:[float(min(np.delete(x,i,axis=0).mean(0)[j] for i in range(G))),float(max(np.delete(x,i,axis=0).mean(0)[j] for i in range(G)))] for j,n in enumerate(names)}}

def selftest(a,cover):
    cf.selftest(a,cover)
    # Synthetic 3-location geometry: approximately 16.7 and 55.7 km at equator.
    p=[{'draw':i,'active':[x,0.02],'inactive':[x,0.]} for i,x in enumerate((0.,.15,.5))]
    v,q=choice(p);assert v is not None and v[1]['draw_ids']==[0,1,2]
    assert q['short_edges']==1 and q['long_edges']>=1
    assert choice(p[:2])[0] is None
    # Exact arithmetic: identical zones/status profiles => zero contrast.
    keys=[str(i) for i in range(11)]
    r={'measurements':{role:{s:{z:{'fractions':dict(zip(keys,[1.]+[0.]*10))} for z in ('near','background')} for s in SIDES} for role in ROLES}}
    assert outcomes(r)['primary_adjusted_turnover_difference']==0.
    print('Distance-match and turnover identity synthetic tests passed',flush=True)

def main():
    p=argparse.ArgumentParser()
    for k in ('helpers','rail-dir','census','cells','out'):p.add_argument('--'+k,type=pathlib.Path)
    p.add_argument('--selftest',action='store_true')
    p.add_argument('--measure',action='store_true')
    p.add_argument('--expected-geometry',type=pathlib.Path)
    p.add_argument('--expected-sha')
    p.add_argument('--old-geometry',type=pathlib.Path)
    args=p.parse_args();sys.path.append(str(args.helpers.resolve()))
    import audit_world_railstatus_local_pair_support as a
    import analyze_world_railstatus_local_worldcover as cover
    selftest(a,cover)
    if args.selftest:return
    if args.measure and (not args.expected_geometry or not args.expected_sha):raise ValueError('Measurement needs authenticated geometry')
    old=load_frozen(args.old_geometry,OLD_SHA,'cell_first_scoped_pair_geometry.json')
    cells=cf.read_cells(args.cells);paths=a.validate_files(args.rail_dir,json.loads(args.census.read_text()))
    if [cells[k] for k in sorted(cells)]!=[{z:r[z] for z in ('key','continent','block')} for r in old['cell_rows']]:raise ValueError('Original cells changed')
    cf.N_DRAWS=N_DRAWS;cf.CAP_PER_CELL=N_DRAWS;cf.SEED=SEED
    local,qa=cf.scan(paths,cells,a)
    sp.equal(qa,old['source_scan'])
    rows=[];selected=[];used=[]
    for n,k in enumerate(sorted(cells),1):
        # New independent RNG draw frame; geometry-only candidate ordering.
        candidates,info=cf.pick(k,local.pop(k),a,cover,args.measure)
        v,q=choice(candidates);record=dict(cells[k],**info,**q,selected=False)
        if v is not None:
            group,dist=v
            if collides(group,used):record['cross_cell_overlap']=True
            else:
                record.update(selected=True,**dist)
                selected.append((cells[k],group));used.extend(group.values())
        rows.append(record)
        if n%40==0:print(json.dumps({'cells_processed':n,'triplets_selected':len(selected)}),flush=True)
    geometry={'cells_attempted':len(rows),'draws':sum(r['draws'] for r in rows),
              'cells_with_short_edge':sum(r['short_edges']>0 for r in rows),'cells_with_long_edge':sum(r['long_edges']>0 for r in rows),
              'cells_with_both_bands_anchor':sum(r['anchors_with_both_bands']>0 for r in rows),
              'selected_triplets':len(selected),'support':support(rows,'selected')}
    out={'version':'distance-matched-habitat-triplets-v1','seed':SEED,'cell_sha256':cf.CELL_SHA,'source_scan':qa,'geometry':geometry,'cell_rows':rows,
         'bands_km':[[a/1000,b/1000] for a,b in BANDS],'max_distance_ratio':MAX_RATIO,'draws_per_cell':N_DRAWS,'old_geometry_sha256':OLD_SHA,
         'limits':['Same height-selected macro geography, new RNG seed and fixed geometry-only selection; not independent imagery or verified operation.','Straight geographic distance, no claim of along-network path or same named railway. Shared anchor within each cell, matched both-status distances.','One triplet per cell, nearest counterpart and original status clearance; 2021 cover vs 2026 map.','No new biology or raw coordinates.']}
    print(json.dumps({'geometry':geometry}),flush=True)
    if args.measure:
        prev=load_frozen(args.expected_geometry,args.expected_sha,'distance_matched_habitat_geometry.json')
        for k in ('geometry','source_scan','cell_rows','seed','bands_km','max_distance_ratio','cell_sha256'):sp.equal(out[k],prev[k])
    if args.measure and geometry['support']['gate_50_20']:
        import rasterio
        tiles=cover.Tiles();measurements=[]
        try:
            with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN='EMPTY_DIR',GDAL_HTTP_TIMEOUT='45',GDAL_HTTP_MAX_RETRY='1',CPL_VSIL_CURL_ALLOWED_EXTENSIONS='.tif'):
                for meta,group in selected:
                    rr=dict(meta,measurements={})
                    for role in ROLES:
                        rr['measurements'][role]={}
                        for s in SIDES:
                            r=group[role]
                            try:rr['measurements'][role][s]=cover.site(tiles,r[s],r['background'])
                            except Exception as e:rr['measurements'][role][s]={'status':'source_or_geometry_error','error_type':type(e).__name__}
                    rr['complete']=all(rr['measurements'][role][s]['status']=='complete' for role in ROLES for s in SIDES)
                    measurements.append(rr)
                    if len(measurements)%16==0:print(json.dumps({'triplets_measured':len(measurements),'complete':sum(r['complete'] for r in measurements)}),flush=True)
        finally:tiles.close()
        out.update(status='measured',measurement_rows=measurements,tile_receipts=tiles.receipts,result=estimate(measurements))
    else:out['status']='geometry_only' if not args.measure else 'insufficient_geometry'
    args.out.parent.mkdir(parents=True,exist_ok=True);args.out.write_text(json.dumps(out,indent=2,allow_nan=False));print(json.dumps({k:v for k,v in out.items() if k not in ('cell_rows','measurement_rows','tile_receipts')},allow_nan=False),flush=True)
if __name__=='__main__':main()
