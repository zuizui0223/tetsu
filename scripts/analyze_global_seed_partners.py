"""Test worldwide plant sharing and correspondence to recorded avian fruit partners."""
import argparse
import json
from pathlib import Path
from zipfile import ZipFile

import duckdb
import numpy as np
import pandas as pd
from analyze_seed_dispersal_boundaries import similarity,train
from analyze_seasonal_rail_resources import ACTIVE,INACTIVE,safe_fit,INVERSE


def probabilities(counts,n):
    totals=counts.sum(axis=1)
    retained=counts.loc[totals>=n]
    sizes=totals.loc[retained.index].to_numpy()
    a=retained.to_numpy()
    i,j=np.nonzero(a)
    f=a[i,j];N=sizes[i]
    certain=N-f<n
    log_miss=np.zeros(len(i))
    for step in range(n):
        log_miss[~certain]+=np.log1p(-f[~certain]/(N[~certain]-step))
    result=np.zeros(a.shape)
    result[i,j]=np.where(certain,1,-np.expm1(log_miss))
    return pd.DataFrame(result,index=retained.index,columns=retained.columns)


def plant_rows(frame,counts,focal,wind):
    data={k:counts.loc[:,counts.columns.isin(names)] for k,names in [('bird',focal),('wind',wind)]}
    prob={k:probabilities(d,20) for k,d in data.items()}
    usable=[]
    for r in frame:
        a,b=r['cells']
        if not all(c in prob[k].index and data[k].loc[c].gt(0).sum()>=3 for c in (a,b) for k in prob):
            continue
        row=r.copy()
        for k,df in data.items():
            n=np.log1p(df.loc[[a,b]].sum(1))
            row[k+'_log_records']=float(n.mean())
            row[k+'_gap']=abs(n.iloc[0]-n.iloc[1])
            row[k+'_similarity']=similarity(prob[k].loc[a].to_numpy(),prob[k].loc[b].to_numpy())
        usable.append(row)
    return usable,{k:dict(species=d.shape[1],records=int(d.sum().sum())) for k,d in data.items()}


def correspondence(frame,plants,birds,links,match_centers=False):
    """Compare real partners to plant-label permutations within regional prevalence strata."""
    prob_p=probabilities(plants,50)
    prob_b=probabilities(birds,100)
    rng=np.random.default_rng(20261204)
    grouped={}
    rows=[]
    for region in sorted({r['continent'] for r in frame}):
        used=[r for r in frame if r['continent']==region and all(c in prob_p.index and c in prob_b.index for c in r['cells'])]
        cells=sorted({c for r in used for c in r['cells']})
        if not cells:
            continue
        pn=plants.loc[cells].sum()
        bn=birds.loc[cells].sum()
        pairs=links[links.plant.isin(pn[pn>0].index)&links.bird.isin(bn[bn>0].index)]
        adjacency=pd.crosstab(pairs.plant,pairs.bird).gt(0)
        if min(adjacency.shape)<10:
            continue
        a=[r['cells'][0] for r in used];b=[r['cells'][1] for r in used]
        y=prob_p.loc[a,adjacency.index].to_numpy()*prob_p.loc[b,adjacency.index].to_numpy()
        bp=prob_b.loc[a,adjacency.columns].to_numpy()*prob_b.loc[b,adjacency.columns].to_numpy()
        x=bp@adjacency.div(adjacency.sum(axis=1),axis=0).to_numpy().T
        blocks=pd.Series([r['blockid'] for r in used])
        weights=1/blocks.map(blocks.value_counts()).to_numpy()
        # Species-specific regional means and boundary means remove regional commonness.
        def center(v):
            v=v-np.average(v,axis=0,weights=weights)
            return v-v.mean(axis=1,keepdims=True)
        order=np.argsort(np.average(y,axis=0,weights=weights),kind="stable")
        bins=np.array_split(order,min(10,len(order)//5))
        if match_centers:
            coords=np.radians([INVERSE.transform((c//100+.5)*200000-17400000,(c%100+.5)*200000-7400000) for c in cells])
            lon,lat=coords.T
            xyz=np.column_stack((np.cos(lat)*np.cos(lon),np.cos(lat)*np.sin(lon),np.sin(lat)))
            pp=prob_p.loc[cells,adjacency.index].to_numpy()
            centroids=(pp.T@xyz)/pp.sum(axis=0)[:,None]
            matched=[]
            for bin_ids in bins:
                remain=list(bin_ids)
                while len(remain)>=12:
                    initial=remain[0]
                    chunk=sorted(remain,key=lambda j:np.linalg.norm(centroids[j]-centroids[initial]))[:6]
                    matched.append(np.array(chunk))
                    remain=[j for j in remain if j not in chunk]
                matched.append(np.array(remain))
            bins=matched
        x=center(x);y=center(y)
        norm=np.linalg.norm(x,axis=1)*np.linalg.norm(y,axis=1)
        if np.any(norm<=0):
            raise ValueError("Degenerate boundary alignment")
        observed=(x*y).sum(1)/norm
        null=np.zeros(len(used));null_mean=[]
        for _ in range(499):
            perm=np.arange(len(order))
            for ix in bins:
                perm[ix]=rng.permutation(ix)
            score=np.einsum('ij,ij->i',x[:,perm],y)/norm
            null+=score/499
            null_mean.append(np.average(score,weights=weights))
        avg=float(np.average(observed,weights=weights))
        for r,obs,noise in zip(used,observed,null):
            rows.append(dict(r,partner_excess=obs-noise))
        grouped[region]=dict(boundaries=len(used),plants=adjacency.shape[0],birds=adjacency.shape[1],
             pairs=int(adjacency.sum().sum()),observed=avg,null_mean=float(np.mean(null_mean)),
             permutation_means=null_mean)
    # Same permutation draw index across independently shuffled continents.
    obs=np.mean([r['observed'] for r in grouped.values()])
    null=np.mean([r.pop('permutation_means') for r in grouped.values()],axis=0)
    controls=[ACTIVE,INACTIVE,'mean_tree_consensus_fullcell','diff_tree_consensus_fullcell','mean_bio1','diff_bio1',
              'mean_log_population_density','mean_log_road_density','horizontal','mean_log_active_normal','mean_log_inactive_normal']
    return dict(continents=grouped,equal_continent_observed=obs,equal_continent_null=float(null.mean()),
                permutation_p=(1+int((null>=obs).sum()))/500,rail_contrast=safe_fit(rows,controls,'partner_excess',{ACTIVE:1,INACTIVE:-1}))


def main(args):
    with ZipFile(args.frame) as z:
        frame=json.loads(z.read(z.namelist()[0]))['years']['2023']
    assert len(frame)==537
    for r in frame:
        r['cells']=[100*r[k][0]+r[k][1] for k in ('a','b')]
        r['blockid']=str((r['continent'],r['block']))
    links=pd.read_csv(args.work/'global_links.csv')
    mode=pd.read_csv(args.work/'global_modes.csv')
    # Restrict wind controls to species consistently labelled only wind across available records.
    sets=mode.groupby('sp')['mode'].agg(frozenset)
    focal=set(links.plant)
    wind=set(sets[sets.map(lambda s:s=={'wind'})].index)-focal
    counts=pd.read_csv(args.work/'global_counts.csv.gz').pivot(index='cell',columns='species',values='records').fillna(0)
    genus=lambda s:s.split()[0]
    shared={genus(s) for s in set(counts)&focal}&{genus(s) for s in set(counts)&wind}
    with ZipFile(args.work/'global_trees.zip') as z:
        tree_table=pd.read_csv(z.open('taxon.txt'),sep='\t',low_memory=False)
    tree_table=tree_table[(tree_table.taxonRank=='species')&(tree_table.taxonomicStatus=='accepted')]
    trees=set(tree_table.genus+' '+tree_table.specificEpithet)
    result={}
    for name,a,b in [('all',focal,wind),('trees',focal&trees,wind&trees),('shared_genera',{s for s in focal if genus(s) in shared},{s for s in wind if genus(s) in shared})]:
        usable,coverage=plant_rows(frame,counts,a,b)
        result[name]=dict(coverage=coverage,pooled=train(usable),outside_Europe=train([r for r in usable if r['continent']!='Europe']))
        if name in ('all','trees'):
            result[name]["leave_continent_out"]={c:train([r for r in usable if r['continent']!=c]).get('bird_minus_wind') for c in sorted({r['continent'] for r in usable})}
        if name=='all':
            pd.DataFrame(usable)[['cells','continent','blockid',ACTIVE,INACTIVE,'bird_similarity','wind_similarity']].to_csv(args.out.with_suffix('.csv'),index=False)
    db=duckdb.connect()
    db.read_parquet(str(args.source/'birds.parquet')).create_view('obs')
    db.read_parquet(str(args.source/'traits.parquet')).create_view('traits')
    birds=db.sql("select cell,name,count(*) n from obs join traits on sp=taxon_id group by all").df().pivot(index='cell',columns='name',values='n').fillna(0)
    result['partner_test']=correspondence(frame,counts.loc[:,counts.columns.isin(focal|wind)],birds,links)
    result['partner_geography_test']=correspondence(frame,counts.loc[:,counts.columns.isin(focal|wind)],birds,links,True)
    args.out.write_text(json.dumps(result,indent=2,allow_nan=False),encoding='utf8')


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    for k in ('work','source','frame','out'):
        parser.add_argument(k,type=Path)
    main(parser.parse_args())
