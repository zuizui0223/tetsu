"""Test plant sharing by dispersal mode and the identity of known bird dispersers."""
import argparse
import json
from collections import Counter
from pathlib import Path
from zipfile import ZipFile

import duckdb
import numpy as np
import pandas as pd
from scipy.stats import hypergeom,t

ACTIVE="cross_active_normal"
INACTIVE="cross_inactive_normal"


def network(directory):
    with ZipFile(directory/"birds.zip") as archive:
        key=next(k for k in archive.namelist() if k.endswith("/networks_migration_seed_dispersal.csv"))
        links=pd.read_csv(archive.open(key),sep=";")
    assert (links.weight>0).all()
    for k in ("plant","bird"):
        links[k]=links[k].str.replace("_"," ",regex=False)
    return links


def probabilities(counts,n):
    total=counts.sum(axis=1)
    p=hypergeom.sf(0,total.to_numpy()[:,None],counts.to_numpy(),n)
    return pd.DataFrame(p,index=counts.index,columns=counts.columns).loc[total>=n]


def similarity(a,b):
    shared=a@b
    return shared/(a.sum()+b.sum()-shared)


def train(rows):
    n=len(rows)
    if not n:
        return {"n":0}
    d=pd.DataFrame(rows)
    counts=d.blockid.value_counts()
    g=len(counts)
    support=dict(n=n,blocks=g,continents=d.continent.value_counts().to_dict(),
                 active_varying_blocks=int(d.groupby("blockid")[ACTIVE].nunique().gt(1).sum()))
    support["status_counts"]={f"active{int(a)}_inactive{int(b)}":int(n) for (a,b),n in d.groupby([ACTIVE,INACTIVE]).size().items()}
    controls=[ACTIVE,INACTIVE,"mean_tree_consensus_fullcell","diff_tree_consensus_fullcell","mean_bio1","diff_bio1",
              "mean_log_population_density","mean_log_road_density","horizontal","mean_log_active_normal","mean_log_inactive_normal",
              "bird_log_records","wind_log_records","bird_gap","wind_gap"]
    data=d[controls+["bird_similarity","wind_similarity"]]
    centered=(data-data.groupby(d.blockid).transform("mean")).div(np.sqrt(d.blockid.map(counts)),axis=0)
    x=centered[controls].to_numpy()
    y=centered.iloc[:,-2:].to_numpy()
    c=np.zeros(len(controls))
    c[:2]=[1,-1]
    inv=np.linalg.pinv(x)
    if g<6 or np.linalg.matrix_rank(x)>=n-g-1 or not np.allclose(c@inv@x,c):
        return dict(**support,status="insufficient independent variation")
    beta=inv@y
    val=c@beta
    influence=pd.DataFrame((c@inv)[:,None]*(y-x@beta)).groupby(d.blockid.to_numpy()).sum().to_numpy()
    for label,contrast in (("bird",[1,0]),("wind",[0,1]),("bird_minus_wind",[1,-1])):
        effect=float(val@contrast)
        hw=t.ppf(.975,g-1)*np.linalg.norm(influence@contrast)*np.sqrt(g/(g-1))
        support[label]=dict(estimate=effect,interval=[effect-hw,effect+hw])
    return support


def partners(rows,plants,birds,links,hwi):
    names=sorted(set(plants)&set(links.plant))
    vectors=sorted(set(birds)&set(links.bird))
    adj=pd.crosstab(links.plant,links.bird).reindex(index=names,columns=vectors,fill_value=0).gt(0)
    adj=adj.loc[adj.any(axis=1)]
    weights=adj.div(adj.sum(axis=1),axis=0).to_numpy()
    y=[];b=[];blocks=[];metadata=[]
    for r in rows:
        a,k=r['cells']
        if not all(c in plants.index and c in birds.index for c in (a,k)):
            continue
        y.append((plants.loc[a,adj.index]*plants.loc[k,adj.index]).to_numpy())
        b.append((birds.loc[a,vectors]*birds.loc[k,vectors]).to_numpy())
        blocks.append(r["blockid"])
        metadata.append(r)
    def demean(x):
        return x-x.mean(0)-x.mean(1)[:,None]+x.mean()
    y=np.array(y);x=np.array(b)@weights.T
    groups=np.array(blocks);keys=np.unique(groups)
    def slope(x,y):
        a=demean(x);b=demean(y)
        return (a*b).sum()/(a*a).sum()
    observed=slope(x,y)
    loo=np.array([slope(x[groups!=g],y[groups!=g]) for g in keys])
    hw=t.ppf(.975,len(keys)-1)*loo.std()*np.sqrt(len(keys)-1)
    rng=np.random.default_rng(20261204)
    null=np.array([slope(x[:,rng.permutation(x.shape[1])],y) for _ in range(999)])
    # Do confirmed partners predict plant co-detection more strongly at active crossings?
    # Plant and boundary intercepts; block-specific slopes control regional covariation.
    def interaction(mask):
        rows=pd.DataFrame(metadata).loc[mask]
        covariates=rows[[ACTIVE,INACTIVE,"mean_tree_consensus_fullcell","mean_bio1","mean_log_road_density"]].to_numpy()
        regional=pd.get_dummies(rows.blockid,dtype=float).to_numpy()
        design=np.column_stack([demean(x[mask]*col[:,None]).ravel() for col in np.column_stack((covariates,regional)).T])
        contrast=np.zeros(design.shape[1])
        contrast[:2]=[1,-1]
        inverse=np.linalg.pinv(design,rcond=1e-9)
        if not np.allclose(contrast@inverse@design,contrast):
            return None
        return float(contrast@inverse@demean(y[mask]).ravel())
    interaction_value=interaction(np.ones(len(y),dtype=bool))
    deletions=[interaction(groups!=g) for g in keys]
    rail={"estimate":interaction_value,"interval":None}
    if interaction_value is not None and None not in deletions:
        width=t.ppf(.975,len(keys)-1)*np.std(deletions)*np.sqrt(len(keys)-1)
        rail["interval"]=[interaction_value-width,interaction_value+width]
    # Compare both wing groups for exactly the same plant species.
    mask_low=hwi.reindex(vectors).lt(21).to_numpy()
    qualifies=adj.iloc[:,mask_low].any(axis=1)&adj.iloc[:,~mask_low].any(axis=1)
    standardized=[]
    for mask in (mask_low,~mask_low):
        w=adj.loc[qualifies].iloc[:,mask]
        w=w.div(w.sum(axis=1),axis=0)
        standardized.append(np.array(b)[:,mask]@w.to_numpy().T)
    def hwi_fit(mask):
        xx=np.column_stack([demean(a[mask]).ravel() for a in standardized])
        yy=demean(y[mask][:,qualifies]).ravel()
        return np.linalg.lstsq(xx,yy,rcond=1e-9)[0]
    vals=hwi_fit(np.ones(len(y),dtype=bool))
    delta=float(vals[0]-vals[1])
    diffs=np.array([hwi_fit(groups!=g)@[1,-1] for g in keys])
    margin=t.ppf(.975,len(keys)-1)*diffs.std()*np.sqrt(len(keys)-1)
    wing=dict(plants=int(qualifies.sum()),low=float(vals[0]),high=float(vals[1]),difference=delta,
              interval=[delta-margin,delta+margin])
    return dict(boundaries=len(y),blocks=len(keys),plants=len(adj),bird_species=int(adj.any(axis=0).sum()),
                links=int(adj.sum().sum()),rail_partner_interaction=rail,partner_HWI=wing,slope=observed,jackknife_interval=[observed-hw,observed+hw],
                one_sided_permutation_p=(1+int(sum(null>=observed)))/1000)


def main(args):
    d=pd.read_csv(args.work/"eudis.csv",sep=";")
    d["species"]=d.Species_POWO.str.extract(r'^([A-Z][a-z-]+ [a-z][a-z-]+)\b')[0]
    d=d[d.Tree_or_Shrub.eq(1)]
    links=network(args.work)
    known=set(links.plant)
    wind=set(d.loc[d.Anemochorous.eq(1)&d.Endozoochorous.eq(0)&~d['Further clarification needed'].fillna('').str.contains('ANE|END'),'species'])-known
    counts=pd.read_csv(args.work/"woody_counts.csv.gz").pivot(index="cell",columns="species",values="records").fillna(0)
    groups={k:counts.loc[:,counts.columns.isin(names)] for k,names in (("bird",known),("wind",wind))}
    pr={k:probabilities(v,20) for k,v in groups.items()}
    with ZipFile(args.frame) as z:
        rows=json.loads(z.read(z.namelist()[0]))["years"]["2023"]
    eligible=[]
    for r in rows:
        r["cells"]=[100*r[s][0]+r[s][1] for s in ("a","b")]
        r["blockid"]=str((r["continent"],r["block"]))
        a,b=r["cells"]
        if not all(c in pr[k].index and (groups[k].loc[c]>0).sum()>=3 for c in (a,b) for k in groups):
            continue
        for k in groups:
            totals=np.log1p(groups[k].loc[[a,b]].sum(1))
            r[k+"_log_records"]=totals.mean()
            r[k+"_gap"]=abs(totals.iloc[0]-totals.iloc[1])
            r[k+"_similarity"]=similarity(pr[k].loc[a].to_numpy(),pr[k].loc[b].to_numpy())
        eligible.append(r)
    c=duckdb.connect()
    c.read_parquet(str(args.source/"birds.parquet")).create_view("obs")
    c.read_parquet(str(args.source/"traits.parquet")).create_view("traits")
    birds=c.sql("select cell,name,count(*) as n from obs join traits on sp=taxon_id group by all").df().pivot(index="cell",columns="name",values="n").fillna(0)
    selected=pd.DataFrame([{k:r[k] for k in ("cells","continent","blockid",ACTIVE,INACTIVE,"bird_similarity","wind_similarity","bird_log_records","wind_log_records")} for r in eligible])
    selected.to_csv(args.output.with_suffix(".csv"),index=False)
    result={"matched_observed_species":{k:v.shape[1] for k,v in groups.items()},"pooled_observations":{k:int(v.sum().sum()) for k,v in groups.items()},
            "all":train(eligible),"Europe":train([r for r in eligible if r['continent']=='Europe']),
            "outside_Europe":train([r for r in eligible if r['continent']!='Europe']),
            "European_partners":partners([r for r in rows if r["continent"]=="Europe"],probabilities(counts,50),probabilities(birds,100),links,pd.read_parquet(args.source/"traits.parquet").set_index("name")["Hand-Wing.Index"])}
    args.output.write_text(json.dumps(result,indent=2),encoding="utf8")


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    for name in ('work','source','frame','output'):
        parser.add_argument(name,type=Path)
    main(parser.parse_args())
