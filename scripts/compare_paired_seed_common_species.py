#!/usr/bin/env python3
"""Common-species follow-up to the two-source paired seed sorting contrast.

Restrict original qualified pair strata to exact matched species observed
discordantly in both sources. Reapply both-outcome gate until stable.
Sensitivity reapplies >=4 informative pairs/road and >=2 roads/region.
Within-species fixed effects absorb all shared species main effects.
Not a causal railway/road comparison: habitat contrast and source confounded.
"""
import argparse, json, math
from collections import defaultdict
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.stats import t
from compare_paired_seed_sorting_sources import road_rows, contrast
from validate_slo_paired_seed_sorting import collect,cluster_meat
from validate_local_global_size_axes import read_slo,read_miren,records,trait_table,name

def grouped(rows,key):
    d=defaultdict(list)
    for r in rows:d[key(r)].append(r)
    return d

def informative(rows):
    return [r for g in grouped(rows,lambda r:r['pair']).values()
            if {r['y'] for r in g}=={0,1} for r in g]

def road_gate(rows):
    roads=grouped(rows,lambda r:r['site'])
    roads={k:v for k,v in roads.items() if len({r['pair'] for r in v})>=4}
    regs=defaultdict(list)
    for k,v in roads.items():regs[v[0]['route']].append(v)
    return [r for vs in regs.values() if len(vs)>=2 for v in vs for r in v]

def common(a,b,strict_road=False):
    a,b=informative(a),informative(b)
    initial=len({r['species'] for r in a}&{r['species'] for r in b})
    rounds=0
    while True:
        rounds+=1
        shared={r['species'] for r in a}&{r['species'] for r in b}
        aa,bb=[informative([r for r in v if r['species'] in shared]) for v in (a,b)]
        if strict_road:bb=road_gate(bb)
        if len(a)==len(aa) and len(b)==len(bb):break
        a,b=aa,bb
        if rounds>1000:raise ValueError('Common-support pruning failed to stabilize')
    assert {r['species'] for r in a}=={r['species'] for r in b}
    return a,b,{'initial_shared_species':initial,'common_species_after_gates':len({r['species'] for r in a}),'rounds':rounds}

def design(rows,study):
    pairs=grouped(rows,lambda r:r['pair'])
    sites=grouped(rows,lambda r:r['site'])
    routes=grouped(rows,lambda r:r['route'])
    w=np.array([1/len(routes)/len({q['site'] for q in routes[r['route']]})/
                len({q['pair'] for q in sites[r['site']]})/len(pairs[r['pair']]) for r in rows])
    if not np.isclose(w.sum(),1):raise ValueError('Incorrect study mass')
    return w

def residualize(V,w,pair,species):
    V=np.asarray(V,dtype=float).copy()
    categories=[]
    for ids in (pair,species):
        unique={v:i for i,v in enumerate(sorted(set(ids),key=str))}
        idx=np.array([unique[v] for v in ids]);n=len(unique)
        mass=np.bincount(idx,weights=w,minlength=n)
        categories.append((idx,n,mass))
    for step in range(2000):
        old=V.copy()
        for idx,n,mass in categories:
            mu=np.zeros((n,V.shape[1]))
            np.add.at(mu,idx,V*w[:,None])
            mu/=mass[:,None]
            V-=mu[idx]
        if np.max(np.abs(V-old))<1e-12:break
    else:raise ValueError('Alternating weighted FE projection failed to converge')
    errors=[]
    for idx,n,mass in categories:
        sums=np.zeros((n,V.shape[1]));np.add.at(sums,idx,V*w[:,None])
        errors.append(float(np.max(np.abs(sums/mass[:,None]))))
    if max(errors)>1e-9:raise ValueError('Residual not orthogonal to fixed effects')
    pi,npair,_=categories[0];si,nspecies,_=categories[1]
    ix=np.r_[pi,npair+si];jx=np.r_[npair+si,pi]
    graph=coo_matrix((np.ones(len(ix)),(ix,jx)),shape=(npair+nspecies,npair+nspecies)).tocsr()
    comp=connected_components(graph,directed=False,return_labels=False)
    return V,{'iterations':step+1,'max_weighted_FE_mean_error':max(errors),'fe_rank':int(npair+nspecies-comp),'components':int(comp)}

def fixed_species(a,b):
    rows=a+b;w=np.r_[design(a,'rail'),design(b,'road')]
    y=np.array([r['y'] for r in rows],float)
    rail=np.r_[np.ones(len(a)),np.zeros(len(b))]
    X=np.array([[r['seed'],r['height']] for r in rows])*rail[:,None]
    pair=[('rail' if i<len(a) else 'road',r['pair']) for i,r in enumerate(rows)]
    spatial=[('rail' if i<len(a) else 'road',r['route']) for i,r in enumerate(rows)]
    species=[r['species'] for r in rows]
    v,qa=residualize(np.column_stack((X,y)),w,pair,species)
    X=v[:,:2];y=v[:,2];n=len(y);p=qa['fe_rank']+2
    if np.linalg.matrix_rank(X)<2 or n<=p:return {'status':'rank_or_df_failure','qa':qa}
    bread=np.linalg.inv(X.T@(w[:,None]*X));beta=bread@(X.T@(w*y));res=y-X@beta
    scores=X*(w*res)[:,None]
    meats=[cluster_meat(scores,ids,p,n) for ids in (spatial,species,list(zip(spatial,species)))]
    df=min(len({r['route'] for r in a}),len({r['route'] for r in b}))-1
    out={'status':'estimated' if df>=7 else 'descriptive_only','beta':beta.tolist(),'df':df,'qa':qa,'contrasts':{}}
    if df<7 or any(m is None for m in meats):return out
    covs={'spatial':bread@meats[0]@bread,'species':bread@meats[1]@bread,'two_way':bread@(meats[0]+meats[1]-meats[2])@bread}
    out['cov_min_eigenvalue']=float(np.linalg.eigvalsh(covs['two_way']).min())
    for j,k in enumerate(('seed','height')):
        q={'delta':float(beta[j])}
        for label,cov in covs.items():
            var=cov[j,j]
            if var<=0:q[label]=None;continue
            se=math.sqrt(var);m=float(beta[j]);q[label]={'se':se,'ci95':[m-t.ppf(.975,df)*se,m+t.ppf(.975,df)*se],'p':float(2*t.sf(abs(m/se),df))}
        out['contrasts'][k]=q
    return out

def panel(a,b,strict_road):
    aa,bb,qa=common(a,b,strict_road)
    support={'rail_n':len(aa),'road_n':len(bb),'rail_pairs':len({r['pair'] for r in aa}),'road_pairs':len({r['pair'] for r in bb}),'rail_routes':len({r['route'] for r in aa}),'road_regions':len({r['route'] for r in bb}),'road_roads':len({r['site'] for r in bb})}
    out={'qa':qa,'support':support}
    if min(support['rail_routes'],support['road_regions'])<2 or qa['common_species_after_gates']<20:return dict(out,status='insufficient_support')
    try:c=contrast(aa,bb)
    except np.linalg.LinAlgError:return dict(out,status='rank_deficient')
    status='estimated' if min(support['rail_routes'],support['road_regions'])>=8 else 'descriptive_only'
    if status!='estimated':c={k:v for k,v in c.items() if k!='contrasts'}
    out.update(status=status,common_species_pair_FE=c,common_species_pair_and_species_FE=fixed_species(aa,bb))
    return out

def selftest():
    a=[dict(pair=i,site=i,route=i,species=s,y=y) for i in range(2) for s,y in [('a',1),('b',0),('c',0)]]
    b=[dict(pair=0,site=0,route=0,species=s,y=y) for s,y in [('a',0),('b',1)]]
    aa,bb,qa=common(a,b)
    assert qa['common_species_after_gates']==2 and len(aa)==4 and len(bb)==2
    pairs=[i for i in range(5) for j in range(6)]
    sp=[j for i in range(5) for j in range(6)]
    V=np.array([[2*i+3*j,(-1)**(i+j)] for i,j in zip(pairs,sp)])
    v,q=residualize(V,np.ones(len(pairs)),pairs,sp)
    assert np.max(np.abs(v[:,0]))<1e-10 and q['fe_rank']==10
    print('Common species and weighted fixed effects tests passed',flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument('--slo',type=Path);p.add_argument('--miren',type=Path);p.add_argument('--out',type=Path);p.add_argument('--selftest',action='store_true');a=p.parse_args();selftest()
    if a.selftest:return
    slo=read_slo(a.slo);mir=read_miren(a.miren)
    names=set(slo['names'].values())|{name(n) for z in mir['by'].values() for v in z.values() for n in v}
    tr,audit=trait_table(names);z=records(a.slo,'zones')
    results={}
    for mn,gate,expected in [(5,.5,[.18944303728126122,-.16730020981700996,-.024773757470813937,.06503441700708523]),(3,.25,[.20510163652862118,-.14450412602372,-.08186892539372266,.12315821247532531])]:
        rr,qa=collect(slo,tr,z,mn,gate);rr=[dict(r,species=slo['names'][r['species']]) for r in rr]
        rd=road_rows(mir,tr,mn,gate)
        replay=contrast(rr,rd)
        if not np.allclose(replay['beta'],expected,atol=1e-9,rtol=0):raise ValueError('Source slope replay failed')
        results[f'{mn}_{gate}']={'all_species_replay':replay,'original_eligible_pairs':panel(rr,rd,False),'reapply_road_region_support':panel(rr,rd,True)}
    out={'version':'paired-seed-common-species-v1','trait_audit':audit,'results':results,'limits':['Exploratory restriction to shared discordant taxa, not independently sampled regional species pools.','Pair plus species FE adjusts shared species main effects, not study-specific habitat or sampling confounding.','The seed x study coefficient is a contrast between source designs, not absolute occurrence or a causal railway effect.','Intervals approximate, >=8 spatial clusters per source for inference; road clusters are regions and rail clusters are routes in Slovenia.','No new observations and no project-wide multiplicity correction.']}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False));print(json.dumps(out,allow_nan=False),flush=True)
if __name__=='__main__':main()
