#!/usr/bin/env python3
"""Direct CzechVeg rail-vs-road context comparison on frozen height/seed traits.

Same-publication/region/decade/area blocks, metadata defined before trait
outcomes. Two endpoints: mean of plot-level species-equal trait means,
and a within-block species regression on balanced recorded prevalence
p_rail/(p_rail+p_road), conditional on being recorded at least once.
Unlike Slovenia BS/BT this is not a paired physical track habitat study.
Original source habitat text is not GPS-verified right-of-way.
"""
import argparse,json,math
from collections import defaultdict,Counter
from pathlib import Path
from statistics import mean,median
import numpy as np
from scipy.stats import t
from validate_czechveg_rail_road_global_size_axes import (HEADER_MD5,SPECIES_MD5,SPECS,verify)
from analyze_CzechVeg_Pladias_rail_road_diaspore_v119 import plot_labels,plot_taxa
from analyze_CzechVeg_rail_road_region_year_area_overlap_v121 import header_source_context
from analyze_CzechVeg_rail_road_same_study_trait_v123 import source_study_meta,common_original_study_blocks
from validate_local_global_size_axes import name,trait_table,H,S,SIZE_SHA,LIFE_SHA,panel_value
from validate_local_height_seed_axes import stats
from validate_slo_paired_seed_sorting import cluster_meat

def profile(ids,tr,mn,gate):
    # Use exact species-level names only; no fuzzy match or imputed life history.
    ids={name(x) for x in ids}
    ids.discard(None)
    elig={x for x in ids if tr.get(x,{}).get('woody')==0 and tr[x].get('annual_nonwoody')==0}
    known={x for x in elig if all(tr[x].get(k) is not None for k in (H,S))}
    if len(known)<mn or len(known)/len(elig)<gate:return None
    return {'species':known,'eligible':len(elig),'known':len(known),
            'values':np.array([mean(tr[x][k] for x in sorted(known)) for k in (S,H)])}

def matched(blocks,profiles,minimum):
    out={}
    for k,v in blocks.items():
        g={a:[profiles[i] for i in v[a] if i in profiles] for a in ('rail','road')}
        if min(map(len,g.values()))>=minimum:out[k]=g
    return out

def block_species(g,tr):
    count={arm:Counter(x for p in ps for x in p['species']) for arm,ps in g.items()}
    nr,nd=len(g['rail']),len(g['road'])
    rows=[]
    for sp in sorted(set(count['rail'])|set(count['road'])):
        a,b=count['rail'][sp]/nr,count['road'][sp]/nd
        rows.append((sp,tr[sp][S],tr[sp][H],a/(a+b),a-b,a+b))
    return rows

def estimate_species(blocks,tr,outcome,frequency_weight=False):
    by=defaultdict(list)
    for k,g in sorted(blocks.items(),key=lambda kv:str(kv[0])):
        z=block_species(g,tr)
        if len(z)<3:continue
        x=np.array([[r[1],r[2]] for r in z]);y=np.array([r[3 if outcome=='relative' else 4] for r in z])
        w=np.array([r[5] if frequency_weight else 1. for r in z]);w/=w.sum()
        x-=w@x;y-=w@y
        by[k[0]].append((x,y,w,[r[0] for r in z],min(map(len,g.values()))))
    if not by:return {'status':'insufficient'}
    XX=[];YY=[];WW=[];study=[];species=[];nb=0
    for title,v in by.items():
        total=sum(z[4] for z in v)
        for x,y,w,sp,overlap in v:
            XX.extend(x);YY.extend(y);WW.extend(w*overlap/total/len(by));study.extend([title]*len(sp));species.extend(sp);nb+=1
    X=np.asarray(XX);y=np.asarray(YY);w=np.asarray(WW);n=len(y);p=nb+2
    out={'n_studies':len(by),'n_blocks':nb,'n_species':len(set(species)),'n_species_block':n}
    if len(by)<2 or len(set(species))<20 or n<=p or np.linalg.matrix_rank(X*np.sqrt(w[:,None]))<2:return dict(out,status='insufficient')
    bread=np.linalg.inv(X.T@(w[:,None]*X));beta=bread@(X.T@(w*y))
    out.update(status='estimated' if len(by)>=8 else 'descriptive_only',beta=beta.tolist(),axes=['seed','height'])
    if out['status']!='estimated':return out
    scores=X*(w*(y-X@beta))[:,None]
    meat=[cluster_meat(scores,ids,p,n) for ids in (study,species,list(zip(study,species)))]
    if any(m is None for m in meat):return dict(out,status='insufficient_cluster_df')
    covs={'study':bread@meat[0]@bread,'species':bread@meat[1]@bread,
          'two_way':bread@(meat[0]+meat[1]-meat[2])@bread}
    out['cov_min_eigenvalue']=float(np.linalg.eigvalsh(covs['two_way']).min())
    df=min(len(by),len(set(species)))-1
    out['terms']={}
    for i,key in enumerate(('seed','height')):
        q={'beta':float(beta[i])}
        for typ,cov in covs.items():
            var=cov[i,i]
            if var<=0:q[typ]=None;continue
            se=math.sqrt(var);b=float(beta[i])
            q[typ]={'se':se,'ci95':[b-t.ppf(.975,df)*se,b+t.ppf(.975,df)*se],'p':float(2*t.sf(abs(b/se),df))}
        out['terms'][key]=q
    loo=[]
    for title in by:
        keep=np.array([s!=title for s in study])
        xx=X[keep];yy=y[keep];ww=w[keep]
        if np.linalg.matrix_rank(xx*np.sqrt(ww[:,None]))==2:
            loo.append(np.linalg.lstsq(xx*np.sqrt(ww[:,None]),yy*np.sqrt(ww),rcond=None)[0])
    out['leave_study_out_beta_range']=np.stack((np.min(loo,axis=0),np.max(loo,axis=0)),axis=1).tolist() if loo else None
    return out

def summarize(blocks,tr):
    by=defaultdict(list)
    counts=Counter()
    for k,g in sorted(blocks.items(),key=lambda kv:str(kv[0])):
        delta=np.mean([p['values'] for p in g['rail']],axis=0)-np.mean([p['values'] for p in g['road']],axis=0)
        by[k[0]].append((delta,min(map(len,g.values()))))
        counts.update({a:len(g[a]) for a in ('rail','road')})
    vals=[np.average([d for d,w in v],axis=0,weights=[w for d,w in v]) for v in by.values()]
    # stats axis order is explicit; generic both_size sign summaries apply.
    means=stats(vals,(S,H))
    return {'blocks':len(blocks),'plots':dict(counts),'plot_mean':means,
            'species_relative_prevalence':estimate_species(blocks,tr,'relative'),
            'species_absolute_prevalence_difference':estimate_species(blocks,tr,'difference'),
            'species_relative_prevalence_frequency_weighted':estimate_species(blocks,tr,'relative',True)}

def selftest():
    p=lambda s:{'species':set(s)}
    tr={'a':{S:1.,H:0.},'b':{S:0.,H:1.},'c':{S:-1.,H:0.}}
    g={'rail':[p('ab'),p('a')],'road':[p('bc'),p('c'),p('c'),p('c')]}
    v={r[0]:r for r in block_species(g,tr)}
    assert v['a'][3]==1 and v['c'][3]==0 and np.isclose(v['b'][3],2/3)
    k=('study','region',2020,'area')
    assert len(matched({k:{'rail':['a','b'],'road':['c','d']}},{s:p(s) for s in 'abcd'},2))==1
    assert not matched({k:{'rail':['a','b'],'road':['c','d']}},{s:p(s) for s in 'abc'},2)
    print('matched block and balanced prevalence synthetic tests passed',flush=True)

def main():
    p=argparse.ArgumentParser()
    for x in ('headers','species','out'):p.add_argument('--'+x,type=Path)
    p.add_argument('--selftest',action='store_true');a=p.parse_args();selftest()
    if a.selftest:return
    verify(a.headers,HEADER_MD5);verify(a.species,SPECIES_MD5)
    plots,qa=plot_labels(a.headers);ctx,qctx=header_source_context(a.headers,plots);meta,qstudy=source_study_meta(a.headers,ctx)
    taxa,qtaxa=plot_taxa(a.species,meta,{}, {})
    if qtaxa['n_original_source_species_csv_records_scanned']!=2510340:raise ValueError('Source rows not replayed')
    taxa={i:{r[0] for r in v} for i,v in taxa.items()}
    tr,audit=trait_table({name(x) for ids in taxa.values() for x in ids})
    # Replay prior height/SSD primary plot support and means before new axes.
    from validate_czechveg_rail_road_global_size_axes import compare
    blocks,support=common_original_study_blocks(meta,taxa,'broad',SPECS[0])
    old={k:q for k,v in taxa.items() if (q:=panel_value(v,name,tr,True,.5,5)) is not None}
    prev=compare(blocks,old,2)
    if prev['plots']!={'rail':142,'road':346} or prev['study_effect']['n']!=25 or not np.allclose(prev['study_effect']['mean'],[-.015497437957013029,.013657398078125493],atol=1e-9,rtol=0):
        raise ValueError('Earlier CzechVeg analysis not reproduced')
    out={}
    for label in ('strict','broad'):
        out[label]={}
        for spec in SPECS:
            blocks,support=common_original_study_blocks(meta,taxa,label,spec)
            panels={}
            for mn,gate in ((5,.5),(3,.25)):
                profiles={k:q for k,v in taxa.items() if (q:=profile(v,tr,mn,gate)) is not None}
                panels[f'{mn}_{gate}']=summarize(matched(blocks,profiles,spec[3]),tr)
            out[label][spec[0]]={'metadata_support':support,'panels':panels}
    result={'version':'czechveg-same-study-height-seed-v1','header_md5':HEADER_MD5,'species_md5':SPECIES_MD5,
            'trait_source':{'LifeForm':LIFE_SHA,'size_archive':SIZE_SHA},'trait_audit':audit,'replay_height_SSD':prev['study_effect'],
            'panels':out,'primary':'strict habitat, same title/region/decade/area class, >=2 plots each; 5 perennial species with both traits and >=50% eligible coverage; plot means and equal species within-block relative prevalence regression with seed and height.',
            'limits':['Strict/broad source text labels do not identify exact rail right-of-way; no common non-infrastructure reference and no experimental assignment.',
                      'Species relative prevalence conditions on recorded union of sampled plots; not a probability of arrival or establishment.',
                      'Publication and taxon clustered approximations; fewer than 8 studies descriptive for regression; overlapping gates exploratory.',
                      'Plot means and prevalence slope different estimands; not a replication of BS minus BT versus roadside minus interior.']}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(result,allow_nan=False,indent=2))
    print(json.dumps(result,allow_nan=False),flush=True)
if __name__=='__main__':main()
