#!/usr/bin/env python3
"""Paired species sorting at original Slovenian ballast shoulder vs toe.
Conditional on being observed in exactly one member of each same-site/side
pair. Pair FE linear probability; equal route > site > side > species weights.
Two-way route and species cluster uncertainty, route-t intervals.
No direct estimate of seed arrival, establishment probability or causality.
"""
import argparse,json,math
from pathlib import Path
from collections import defaultdict,Counter
import numpy as np
from scipy.stats import t as student
from validate_local_global_size_axes import read_slo,records,trait_table,H,S,D,SLO_SHA,SIZE_SHA,LIFE_SHA
from validate_local_height_seed_axes import profile,rail

def groups(xs):
    d=defaultdict(list)
    for i,v in enumerate(xs):d[v].append(i)
    return d

def cluster_meat(scores,ids,p,n):
    g=groups(ids);G=len(g)
    if G<=1 or n<=p:return None
    z=np.array([scores[ix].sum(axis=0) for ix in g.values()])
    return z.T@z * G/(G-1)*(n-1)/(n-p)

def fit(rows,terms=('seed','height'),family=False,guild=False,cover=False,loo=True):
    # Outcome conditional on discordance, not a census of all species at risk.
    # Exclude pair strata with only one outcome or no within-pair variation.
    pairgroups=groups([r['pair'] for r in rows])
    rows=[rows[i] for ix in pairgroups.values() if {rows[j]['y'] for j in ix}=={0,1} for i in ix]
    if not rows:return {'status':'insufficient','n':0}
    names=list(terms)
    if cover:names+=['seed_x_sparse','height_x_sparse']
    extras={}
    for field,use in [('family',family),('guild',guild)]:
        if not use:continue
        vals=sorted({r[field] for r in rows})
        if len(vals)>1:extras[field]=vals[1:];names.extend(field+'='+v for v in vals[1:])
    X=np.asarray([[r['seed'] if q=='seed' else r['height'] if q=='height' else r['seed']*r['sparse'] if q=='seed_x_sparse' else r['height']*r['sparse'] if q=='height_x_sparse' else float(r[q.split('=',1)[0]]==q.split('=',1)[1]) for q in names] for r in rows])
    y=np.array([r['y'] for r in rows],float)
    pairs=groups([r['pair'] for r in rows]);sites=defaultdict(set);routes=defaultdict(set)
    for k,ix in pairs.items():
        r=rows[ix[0]];sites[r['site']].add(k);routes[r['route']].add(r['site'])
    w=np.empty(len(rows))
    for k,ix in pairs.items():
        r=rows[ix[0]]
        w[ix]=1/len(routes[r['route']])/len(sites[r['site']])/len(ix)
        X[ix]-=X[ix].mean(axis=0);y[ix]-=y[ix].mean()
    w*=len(rows)/w.sum()
    # Some nuisance dummies have no within-pair support; drop deterministically.
    # Never drop the predeclared seed/height/interaction terms.
    keep=[];rank=0
    for j in range(len(names)):
        new=np.linalg.matrix_rank(X[:,keep+[j]]*np.sqrt(w[:,None]))
        if new>rank:keep.append(j);rank=new
        elif j<len(terms)+(2 if cover else 0):return {'status':'rank_deficient','term':names[j]}
    X=X[:,keep];names=[names[j] for j in keep]
    if len(routes)<8 or len({r['species'] for r in rows})<20:return {'status':'insufficient','n':len(rows),'routes':len(routes)}
    XtWX=X.T@(w[:,None]*X);bread=np.linalg.inv(XtWX);beta=bread@(X.T@(w*y));res=y-X@beta
    scores=X*(w*res)[:,None]
    rid=[r['route'] for r in rows];sid=[r['species'] for r in rows];p=len(names)+len(pairs)
    meats=[cluster_meat(scores,ids,p,len(rows)) for ids in (rid,sid,list(zip(rid,sid)))]
    if any(m is None for m in meats):return {'status':'insufficient_cluster_df'}
    covs={'route':bread@meats[0]@bread,'species':bread@meats[1]@bread,'two_way':bread@(meats[0]+meats[1]-meats[2])@bread}
    dof=min(len(routes),len(set(sid)))-1
    result={'status':'estimated','n':len(rows),'pairs':len(pairs),'sites':len(sites),'routes':len(routes),'species':len(set(sid)),'shoulder_only':int(sum(r['y'] for r in rows)),'toe_only':int(sum(1-r['y'] for r in rows)),'terms':{},'covariance_min_eigenvalue':float(np.linalg.eigvalsh(covs['two_way']).min())}
    for j,k in enumerate(names):
        q={'beta':float(beta[j])}
        for label,cov in covs.items():
            v=cov[j,j]
            if v<=0:q[label]=None;continue
            se=math.sqrt(v);crit=student.ppf(.975,dof);q[label]={'se':se,'ci95':[float(beta[j]-crit*se),float(beta[j]+crit*se)],'p':float(2*student.sf(abs(beta[j]/se),dof))}
        result['terms'][k]=q
    if loo:
        rr=[fit([r for r in rows if r['route']!=v],terms,family,guild,cover,False) for v in sorted(routes)]
        for k in terms:
            vals=[v['terms'][k]['beta'] for v in rr if v['status']=='estimated']
            result['terms'][k]['leave_route_out']={'n':len(vals),'min':min(vals) if vals else None,'max':max(vals) if vals else None}
    return result

def collect(src,tr,zones,mn,gate,source_perennial=False):
    out=[];qa=Counter();zone_cov={}
    for r in zones:
        if r['area'] in ('BS','BT') and r['area_side'] in ('L','R'):
            v=r['cover'];zone_cov[r['location_id'],r['area_side'],r['area']]=float(v) if isinstance(v,(float,int)) and math.isfinite(v) and 0<=v<=100 else None
    for (site,side),z in sorted(src['by'].items()):
        if not {'BS','BT'}<=set(z):continue
        def known(ids):
            eligible={i for i in ids if tr.get(src['names'].get(i),{}).get('woody')==0 and tr[src['names'][i]].get('annual_nonwoody')==0 and (not source_perennial or src['tax'].get(i,{}).get('Lifespan.categories')=='perennial')}
            k={i for i in eligible if all(tr[src['names'][i]].get(a) is not None for a in (H,S))}
            return k,len(eligible)
        a,na=known(z['BS']);b,nb=known(z['BT'])
        if min(len(a),len(b))<mn or min(len(a)/na,len(b)/nb)<gate:continue
        qa['eligible_pairs']+=1;qa['both_zone_species_pair_incidence']+=len(a&b);qa['shoulder_only_before_FE']+=len(a-b);qa['toe_only_before_FE']+=len(b-a)
        for i in sorted(a^b):
            q=tr[src['names'][i]];tax=src['tax'].get(i,{})
            out.append({'pair':(site,side),'site':site,'route':src['meta'][site]['track_section_number'],'species':i,'y':int(i in a),'seed':q[S],'height':q[H],'family':tax.get('Family') or 'UNKNOWN','guild':tax.get('Diaspore.strategy') or 'UNKNOWN','cover_bs':zone_cov.get((site,side,'BS')),'cover_bt':zone_cov.get((site,side,'BT'))})
    return out,dict(qa)

def coverrows(rows,mode):
    v=[r.copy() for r in rows if r['cover_bs'] is not None and r['cover_bt'] is not None]
    def score(r):return -r['cover_bs'] if mode=='absolute' else r['cover_bt']-r['cover_bs']
    unique={r['pair']:score(r) for r in v}
    if not unique:return [],None
    a=np.array(list(unique.values()));iqr=np.quantile(a,.75)-np.quantile(a,.25)
    if iqr<=0:return [],None
    for r in v:r['sparse']=(score(r)-np.median(a))/iqr
    return v,{'pair_median':float(np.median(a)),'pair_IQR':float(iqr),'n_pairs':len(a),'definition':'negative shoulder cover' if mode=='absolute' else 'toe minus shoulder cover'}

def selftest():
    # Exact recovery under balanced, deterministic repeated within-pair outcomes.
    # Pair-specific additive shifts must not affect within-pair covariance.
    rows=[]
    for route in range(9):
        for j in range(30):
            rows.append(dict(pair=(route,0),site=route,route=route,species=j,y=j%2,seed=float(j%2),height=float(j%3),family='F',guild='G',cover_bs=10+route,cover_bt=40+route))
    a=fit(rows,loo=False);assert a['status']=='estimated' and abs(a['terms']['seed']['beta']-1)<1e-10
    v,meta=coverrows(rows,'absolute');assert len(v)==270 and meta['pair_IQR']>0
    print('paired fixed-effect synthetic checks passed',flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument('--slo',type=Path);p.add_argument('--out',type=Path);p.add_argument('--selftest',action='store_true');a=p.parse_args();selftest()
    if a.selftest:return
    src=read_slo(a.slo);tr,audit=trait_table(set(src['names'].values()));zones=records(a.slo,'zones')
    # Replay the source-paired mean comparison before fitting sorting models.
    replay=rail(src,tr,(H,S),True,5,.5)
    if replay['sites']!=48 or replay['result']['n']!=14 or not np.allclose(replay['result']['mean'],[-.005786,.118616],atol=2e-5,rtol=0):raise ValueError('Previous strict paired means failed replay: '+str(replay['result']))
    panels={}
    for mn,gate,sp in ((5,.5,False),(3,.25,False),(5,.5,True)):
        rows,qa=collect(src,tr,zones,mn,gate,sp);k=f'min{mn}_gate{gate}_source_perennial{sp}'
        result={'qa':qa,'seed_only':fit(rows,('seed',)),'height_adjusted':fit(rows),'family_adjusted':fit([r for r in rows if r['family']!='UNKNOWN'],family=True),'guild_adjusted':fit([r for r in rows if r['guild']!='UNKNOWN'],guild=True)}
        for mode in ('absolute','relative'):
            rr,meta=coverrows(rows,mode)
            result['cover_'+mode]={'definition':meta,'same_sample_main':fit(rr),'interaction':fit(rr,cover=True)}
        panels[k]=result
    out={'version':'paired-local-seed-sorting-v1','source':{'slo':SLO_SHA,'LifeForm':LIFE_SHA,'size_archive':SIZE_SHA},'trait_audit':audit,'replay':replay,'panels':panels,'primary':'strict perennial >=5/50% per member, seed + height, two-way route/species cluster; side-pair FE; conditional on discordant recorded taxa; equal route/site/side weights','limits':['The same species can occur across routes; two-way cluster intervals approximate with few routes, negative cluster variances reported unavailable','All analyses exploratory given observed prior mean contrast','Cover is contemporaneous source vegetation cover, not experimental resource or establishment; invalid >100 and missing excluded','Conditional on record in at least one zone, neither non-detection nor occurrence identifies arrival or establishment','Fixed species-level traits cannot identify individual plasticity or genetic adaptation']}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,allow_nan=False,indent=2));print(json.dumps(out,allow_nan=False),flush=True)
if __name__=='__main__':main()
