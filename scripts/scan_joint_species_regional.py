#!/usr/bin/env python3
"""Complete-case joint trait summary on the frozen original annual census.
Export only coarse aggregate cells, not species lists or records."""
import argparse, hashlib, json
from collections import defaultdict
from pathlib import Path
from statistics import mean
H='height_nonwoody'; D='stem_density_nonwoody'; S='seed_mass_nonwoody'
FROZEN='3c7bfbb3e7eeb0e2b7abfdcdf6bcf0d219e89b3b0811ac2430c4b7655e4aaa13'
YEARS=('2023','2024','2025')

def summary(species, life, fam, perennial=False, triple=False):
    eligible=[t for t in species if life.get(t,{}).get('woody')==0 and (not perennial or life[t].get('annual_nonwoody')==0)]
    complete=[t for t in eligible if all(life[t].get(k) is not None for k in ((H,D,S) if triple else (H,D)))]
    x=[life[t][H] for t in complete]; y=[life[t][D] for t in complete]; n=len(x)
    out={'eligible':len(eligible),'joint_known':n,'known_height':sum(life[t].get(H) is not None for t in eligible),'known_ssd':sum(life[t].get(D) is not None for t in eligible)}
    if not n:
        out.update(height=None,ssd=None,low_height=None,high_ssd=None,low_high=None,joint_excess=None,covariance=None,within_family_excess=None,family_known=0,seed_mass=None);return out
    hx,dy=mean(x),mean(y);a=[v<0 for v in x];b=[v>0 for v in y];j=sum(p and q for p,q in zip(a,b))/n
    groups=defaultdict(list)
    for i,t in enumerate(complete):
        if t in fam:groups[fam[t]].append(i)
    observed=expected=fn=0
    for ids in groups.values():
        if len(ids)<2:continue
        fn+=len(ids);observed+=sum(a[i] and b[i] for i in ids);expected+=sum(a[i] for i in ids)*sum(b[i] for i in ids)/len(ids)
    out.update(height=hx,ssd=dy,low_height=mean(a),high_ssd=mean(b),low_high=j,joint_excess=j-mean(a)*mean(b),covariance=mean((v-hx)*(w-dy) for v,w in zip(x,y)),within_family_excess=(observed-expected)/fn if fn else None,family_known=fn,seed_mass=mean(life[t][S] for t in complete) if triple else None)
    return out

def selftest():
    life={1:{'woody':0,'annual_nonwoody':0,H:-1,D:1,S:2},2:{'woody':0,'annual_nonwoody':0,H:1,D:-1,S:3},3:{'woody':0,'annual_nonwoody':1,H:-2,D:2},4:{'woody':0,'annual_nonwoody':0,H:1},5:{'woody':1,H:1,D:2},6:{'woody':0,H:1,D:1}}
    f={t:1 for t in life};s=summary(set(life),life,f,True,True)
    assert (s['eligible'],s['joint_known'],s['low_high'],s['joint_excess'],s['covariance'],s['within_family_excess'],s['seed_mass'])==(3,2,.5,.25,-1.,.25,2.5)
    assert summary({5},life,f)['joint_known']==0
    assert summary(set(life),life,f)['joint_known']==4
    print('synthetic tests passed')

from statistics import median, pstdev

def eligible_set(ids, life, perennial=False, triple=False):
    return {t for t in ids if life.get(t,{}).get('woody')==0 and (not perennial or life[t].get('annual_nonwoody')==0)}

def known_set(ids, life, triple=False):
    return {t for t in ids if all(life[t].get(k) is not None for k in ((H,D,S) if triple else (H,D)))}

def regional_summary(eligible, focal, pool, life, fam, n_neighbors, minimum=20, minimum_pool=100):
    n=len(focal);npool=len(pool)
    out={'eligible':len(eligible),'joint_known':n,'pool_n':npool,'n_neighbors':n_neighbors,'shared_fraction':len(focal&pool)/n if n else None}
    if n<minimum or npool<minimum_pool or n_neighbors<3:
        return dict(out,status='insufficient')
    poolx=[life[t][H] for t in sorted(pool)];pooly=[life[t][D] for t in sorted(pool)]
    mh,md=median(poolx),median(pooly);sx,sy=pstdev(poolx),pstdev(pooly)
    if min(sx,sy)<=1e-10:return dict(out,status='zero_reference_variance')
    def stats(ids):
        vals=[(life[t][H],life[t][D]) for t in sorted(ids)]
        x,y=zip(*vals);nn=len(x);hx,dy=mean(x),mean(y)
        a=[v<mh for v in x];b=[v>md for v in y];px,py=mean(a),mean(b);j=mean(u and v for u,v in zip(a,b))
        return {'height':hx,'ssd':dy,'low':px,'high':py,'joint':j,'excess':(j-px*py)*nn/(nn-1) if nn>1 else None,'cov':sum((v-hx)*(w-dy) for v,w in vals)/(nn-1)/(sx*sy) if nn>1 else None}
    f=stats(focal);p=stats(pool)
    out.update(status='estimated',reference_height_median=mh,reference_ssd_median=md,reference_height_sd=sx,reference_ssd_sd=sy,focal=f,reference=p,
        height_delta=(f['height']-p['height'])/sx,ssd_delta=(f['ssd']-p['ssd'])/sy,covariance_delta=f['cov']-p['cov'],
        median_threshold_supported=min(p['low'],1-p['low'],p['high'],1-p['high'])>=.2)
    for k in ('low','high','joint','excess'):out[k+'_delta']=f[k]-p[k] if out['median_threshold_supported'] else None
    pf=defaultdict(set);ff=defaultdict(set)
    for t in pool:
        if t in fam:pf[fam[t]].add(t)
    for t in focal:
        if t in fam:ff[fam[t]].add(t)
    counts=0;family_delta={k:0. for k in ('height','ssd','joint','low','high')};family_cov=0.;family_cov_n=0
    for family,ids in sorted(ff.items()):
        ref_ids=pf.get(family,set())
        if len(ref_ids)<10:continue
        a,b=stats(ids),stats(ref_ids);nn=len(ids);counts+=nn
        for k in family_delta:family_delta[k]+=nn*(a[k]-b[k])
        if nn>=2:
            family_cov+=(nn-1)*(a['excess']-b['excess']);family_cov_n+=nn-1
    out['family_known']=counts;out['family_coverage']=counts/n
    for k,v in family_delta.items():out['family_'+k+'_delta']=(v/counts/(sx if k=='height' else sy if k=='ssd' else 1)) if counts else None
    out['family_excess_delta']=family_cov/family_cov_n if family_cov_n else None
    return out

def regional_selftest():
    life={1:{'woody':0,H:-1,D:1},2:{'woody':0,H:-1,D:-1},3:{'woody':0,H:1,D:1},4:{'woody':0,H:1,D:-1}}
    p=set(life);f={1,4};q=regional_summary(f,f,p,life,{},3,minimum=2,minimum_pool=4)
    assert q['status']=='estimated' and q['reference']['joint']==.25 and q['focal']['joint']==.5
    assert abs(q['joint_delta']-.25)<1e-12 and abs(q['excess_delta']-.5)<1e-12
    assert regional_summary(f,f,p,life,{},2,minimum=2,minimum_pool=4)['status']=='insufficient'
    print('regional pool synthetic tests passed',flush=True)

def regional_grids(target,c,life,fam,bucket):
    # Geometry held fixed across all three years. Reference uses the UNION
    # of species in neighboring eligible census cells, excluding the focal cell.
    # Offsets are equal-area grid steps, not claimed geodesic distances.
    common=set.intersection(*(set(c[y]) for y in YEARS))
    neighborhoods={r:{k:[(k[0]+i,k[1]+j) for i in range(-r,r+1) for j in range(-r,r+1) if (i or j) and (k[0]+i,k[1]+j) in common] for k in common} for r in (1,2)}
    out={}
    for y in YEARS:
        out[y]={}
        for label,perennial,triple in [('all_pair',False,False),('perennial_pair',True,False),('perennial_triple',True,True)]:
            records={k:[] for k in common}
            for side in (None,0,1):
                es={};ks={}
                for k in common:
                    t=target[y].get(k,bucket())
                    ids=t[1] if side is None else t[4][side]
                    es[k]=eligible_set(ids,life,perennial,triple);ks[k]=known_set(es[k],life,triple)
                for k in sorted(common):
                    vals={}
                    for radius in (1,2):
                        neigh=neighborhoods[radius][k]
                        pool=set().union(*(ks[v] for v in neigh))
                        vals[str(radius)]=regional_summary(es[k],ks[k],pool,life,fam,len(neigh),minimum=20 if side is None else 10)
                    records[k].append(vals)
            out[y][label]=[{'key':list(k),'full':vals[0],'halves':vals[1:]} for k,vals in sorted(records.items())]
            print(json.dumps({'regional_pool_year':y,'panel':label,'n_cells':len(common),'estimated_radius2':sum(v[0]['2']['status']=='estimated' for v in records.values())}),flush=True)
    return out

def main():
    p=argparse.ArgumentParser();p.add_argument('--annual-size',type=Path);p.add_argument('--out',type=Path);p.add_argument('--selftest',action='store_true');p.add_argument('--work',type=Path,default=Path('source/recovered_inat'));a=p.parse_args()
    selftest();regional_selftest()
    if a.selftest:return
    if not a.annual_size or not a.out:p.error('--annual-size and --out required')
    from scan_world_railstatus_plant_size_temporal import scan,compare
    from scan_world_railstatus_verified_plant_size import (taxonomy,source_client,taxonomy_metadata,load_life,fetch_fig,parse_scaled,add_size,LIFE_SHA,SIZE_SHA,AXES,OLD,bucket,full_counts,split_counts,summarize,family_refs,SALT)
    raw=a.annual_size.read_bytes()
    if hashlib.sha256(raw).hexdigest()!=FROZEN:raise ValueError('Annual input digest changed')
    old=json.loads(raw)
    if old['version']!='railstatus-annual-verified-plant-size-v1' or old['width']!=200000 or not old['exact_annual_counts_and_2025_moments_replay'] or old['split_seed']!=SALT.decode():raise ValueError('Wrong annual source')
    maps={y:{tuple(r['key']):r for r in old['grids'][y]} for y in YEARS}
    c={y:{k:(tuple(r['full']),tuple(tuple(x) for x in r['halves'])) for k,r in maps[y].items()} for y in YEARS}
    from recover_joint_species_archive import install
    client=source_client();provenance=install(client,a.work);canonical,_,sha=taxonomy(client)
    exact_taxonomy=(sha==old['taxa_sha256'])
    if provenance['mode']=='exact_object_versions' and not exact_taxonomy:raise ValueError('Exact taxonomy hash changed')
    names,allowed,fam,_=taxonomy_metadata(client,canonical,sha);life=load_life(names['plants'],allowed['plants'])
    rows,audit=parse_scaled(fetch_fig(25600650,45643398,SIZE_SHA));audit.update(add_size(life,rows,names['plants'],allowed['plants']));audit.update(taxonomy_sha256=sha,LifeForm_sha256=LIFE_SHA)
    if {k:v for k,v in audit.items() if k!='taxonomy_sha256'}!={k:v for k,v in old['source'].items() if k!='taxonomy_sha256'}:raise ValueError('Prior trait source or taxonomy match counts changed')
    ref=family_refs(life,fam,'plants');del names,rows
    full,target,qa,osha=scan(client,canonical,allowed['plants'],c)
    if qa!=old['qa']:raise ValueError('Original observation census not replayed')
    exact_observations=(osha==old['obs_sha256'])
    if provenance['mode']=='exact_object_versions' and not exact_observations:raise ValueError('Exact observation hash changed')
    grids={}
    for y in YEARS:
        if set(full[y])!=set(c[y]):raise ValueError('Annual geography changed')
        rr=[]
        for k,v in sorted(full[y].items()):
            f=full_counts(v);h=tuple(tuple(x) for x in split_counts(v))
            if (f,h)!=c[y][k]:raise ValueError('Annual count mismatch')
            t=target[y].get(k,bucket());ss=[t[1],*t[4]];cnt=[full_counts(t),*split_counts(t)]
            qq=[{'counts':q,'traits':summarize(s,life,fam,ref,'plants')} for s,q in zip(ss,cnt)]
            compare({'target_full':qq[0],'target_halves':qq[1:]},maps[y][k])
            new=[{'counts':q,'all_pair':summary(s,life,fam),'perennial_pair':summary(s,life,fam,True),'all_triple':summary(s,life,fam,triple=True),'perennial_triple':summary(s,life,fam,True,True)} for s,q in zip(ss,cnt)]
            rr.append({'key':k,'full':f,'halves':h,'target_full':new[0],'target_halves':new[1:]})
        grids[y]=rr
        print(json.dumps({'year':y,'n_cells':len(rr),'joint_20_cells':{k:sum(r['target_full'][k]['joint_known']>=20 for r in rr) for k in ('all_pair','perennial_pair','all_triple','perennial_triple')}}),flush=True)
    regional=regional_grids(target,c,life,fam,bucket)
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps({'version':'joint-species-regional-pool-v1','regional':regional,'input_sha256':FROZEN,'obs_sha256':osha,'taxa_sha256':sha,'source':audit,'exact_all_year_replay':True,'exact_original_compressed_hashes':exact_taxonomy and exact_observations,'historical_source':provenance,'original_obs_sha256':old['obs_sha256'],'original_taxa_sha256':old['taxa_sha256'],'threshold':'regional complete-case reference median; old zero-threshold grids retained for audit','reference':'species union of fixed common annual candidate neighbors, Chebyshev radii 1 and 2, focal cell excluded; observer halves separate','qa':qa,'grids':grids},allow_nan=False))
if __name__=='__main__':main()
