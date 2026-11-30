"""Fixed additional measured leaf-economic axes in the same author trait matrix.
No imputation, no relogging, and no assumption that plant traits measure soil nutrients.
"""
from collections import defaultdict
from statistics import mean, pstdev
import numpy as np
from scan_world_railstatus_disturbance_traits import exact,number
from scan_world_railstatus_verified_plant_size import AXES
SLA='sla_nonwoody'
LN='leaf_n_nonwoody'
LEAF=(SLA,LN)
H,S,D=AXES
PANELS={'sla':(SLA,), 'leaf_n':(LN,), 'leaf_pair':LEAF, 'five_traits':(H,D,S,SLA,LN)}
YEARS=('2023','2024','2025')

def add_leaf(life,rows,names,allowed):
    audit={}
    for source,key in zip(('sla','ln'),LEAF):
        values=np.array([v for r in rows if (v:=number(r[source])) is not None])
        if len(values)<1000 or np.max(np.abs(values))>20 or abs(values.mean())>.001 or abs(values.std(ddof=1)-1)>.001:
            raise ValueError('Additional measured trait source is not author log-scaled: '+source)
        audit[key]={'source_known':int(len(values)),'source_mean':float(values.mean()),'source_sample_sd':float(values.std(ddof=1))}
    for t,r in exact(rows,'species',names,allowed).items():
        if life.get(t,{}).get('woody')!=0:continue
        for source,key in zip(('sla','ln'),LEAF):
            v=number(r[source])
            if v is not None:life[t][key]=v
    for key in LEAF:
        audit[key]['matched_nonwoody']=sum(key in q for q in life.values())
        audit[key]['matched_perennial']=sum(key in q and q.get('annual_nonwoody')==0 for q in life.values())
    return audit

def eligible(ids,life):
    return {i for i in ids if life.get(i,{}).get('woody')==0 and life[i].get('annual_nonwoody')==0}
def known(ids,life,axes):
    return {i for i in ids if all(life[i].get(k) is not None for k in axes)}

def summarize(focal,reference,eligible_n,life,fam,axes,n_neighbors,min_n=20,min_pool=100):
    out={'eligible':eligible_n,'known':len(focal),'pool_known':len(reference),'n_neighbors':n_neighbors}
    if len(focal)<min_n or len(reference)<min_pool or n_neighbors<3:
        return dict(out,status='insufficient')
    fp=defaultdict(set);rp=defaultdict(set)
    for i in focal:
        if i in fam:fp[fam[i]].add(i)
    for i in reference:
        if i in fam:rp[fam[i]].add(i)
    out['status']='estimated'
    out['traits']={}
    for axis in axes:
        x=[life[i][axis] for i in sorted(focal)]
        z=[life[i][axis] for i in sorted(reference)]
        f,r=mean(x),mean(z);sd=pstdev(z);obs=exp=0.;n=0
        for family,ids in sorted(fp.items()):
            ref=rp.get(family,set())
            if len(ref)<10:continue
            m=len(ids);n+=m;obs+=sum(life[i][axis] for i in sorted(ids));exp+=m*mean(life[i][axis] for i in sorted(ref))
        out['traits'][axis]={'focal':f,'reference':r,'delta':f-r,'relative_delta':(f-r)/sd if sd>1e-10 else None,'family_delta':(obs-exp)/n if n else None,'family_known':n}
    return out

def leaf_grids(target,c,life,fam,bucket,full_counts,split_counts):
    common=set.intersection(*(set(c[y]) for y in YEARS))
    neighborhoods={r:{k:[(k[0]+i,k[1]+j) for i in range(-r,r+1) for j in range(-r,r+1) if (i or j) and (k[0]+i,k[1]+j) in common] for k in common} for r in (1,2)}
    out={}
    for y in YEARS:
        out[y]=[]
        for side in (None,0,1):
            subsets={};counts={}
            for k in common:
                t=target[y].get(k,bucket());ids=t[1] if side is None else t[4][side]
                subsets[k]=eligible(ids,life);counts[k]=full_counts(t) if side is None else split_counts(t)[side]
            profiles={k:{'counts':counts[k],'panels':{}} for k in common}
            for label,axes in PANELS.items():
                ks={k:known(v,life,axes) for k,v in subsets.items()}
                for k in sorted(common):
                    vals={}
                    for r in (1,2):
                        neighbors=neighborhoods[r][k];pool=set().union(*(ks[v] for v in neighbors))
                        vals[str(r)]=summarize(ks[k],pool,len(subsets[k]),life,fam,axes,len(neighbors),min_n=20 if side is None else 10)
                    profiles[k]['panels'][label]=vals
            out[y].append([{'key':list(k),**profiles[k]} for k in sorted(common)])
        print({'year':y,'common_cells':len(common),'estimated_radius2':{p:sum(r['panels'][p]['2']['status']=='estimated' for r in out[y][0]) for p in PANELS}},flush=True)
    return out

def selftest():
    life={1:{'woody':0,'annual_nonwoody':0,SLA:0.,LN:0.},2:{'woody':0,'annual_nonwoody':0,SLA:2.,LN:4.},3:{'woody':0,'annual_nonwoody':0,SLA:1.,LN:2.},4:{'woody':0,'annual_nonwoody':1,SLA:7.,LN:7.}}
    assert eligible(set(life),life)=={1,2,3}
    q=summarize({2},{1,3},1,life,{},LEAF,3,1,2)
    assert q['traits'][SLA]['delta']==1.5 and q['traits'][LN]['delta']==3.
    assert summarize({2},{1,3},1,life,{},LEAF,2,1,2)['status']=='insufficient'
    print('leaf economic summaries synthetic checks passed',flush=True)
