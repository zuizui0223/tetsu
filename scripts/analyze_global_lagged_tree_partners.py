"""Lagged avian partner sharing and tree assemblages on the six-continent 200-km frame."""
import argparse
from pathlib import Path
import json
from collections import Counter
from zipfile import ZipFile

import duckdb
import numpy as np
import pandas as pd

from analyze_global_seed_partners import probabilities
from analyze_seasonal_rail_resources import ACTIVE, INACTIVE, INVERSE, safe_fit

CONTROLS = [ACTIVE, INACTIVE, "mean_tree_consensus_fullcell", "diff_tree_consensus_fullcell",
            "mean_bio1", "diff_bio1", "mean_log_population_density", "mean_log_road_density",
            "horizontal", "mean_log_active_normal", "mean_log_inactive_normal"]


def inputs(work):
    folder = work/"seed_macro"
    with ZipFile(work/"plant_bird_bridge/bird537.zip") as z:
        frame = json.loads(z.read(z.namelist()[0]))["years"]["2023"]
    links = pd.read_csv(folder/"global_links.csv")[["plant","bird"]].drop_duplicates()
    with ZipFile(folder/"global_trees.zip") as z:
        tax = pd.read_csv(z.open("taxon.txt"), sep="\t", low_memory=False)
    tax = tax[tax.taxonRank.eq("species") & tax.taxonomicStatus.eq("accepted")]
    trees = set(tax.genus+" "+tax.specificEpithet)
    annual = pd.read_csv(folder/"global_annual_counts.csv.gz")
    annual = annual[annual.species.isin(trees)]
    totals = pd.read_csv(folder/"global_counts.csv.gz")
    totals = totals[totals.species.isin(trees)].set_index(["cell","species"]).records
    def period(years):
        return annual[annual.year.isin(years)].groupby(["cell","species"]).records.sum()
    last = totals.sub(period([2023,2024]), fill_value=0)
    assert last.min() >= 0
    plant = [probabilities(x.unstack(fill_value=0).fillna(0), 20)
             for x in (period([2021,2022]), period([2024]), last, period([2021]), period([2022]))]
    db = duckdb.connect()
    db.read_parquet(str(work/"season_macro/birds.parquet")).create_view("obs")
    db.read_parquet(str(work/"season_macro/traits.parquet")).create_view("traits")
    bird = db.sql("select cell,name,count(*) n from obs join traits on sp=taxon_id where year=2023 group by all").df()
    bird = probabilities(bird.pivot(index="cell",columns="name",values="n").fillna(0),100)
    return frame, links, plant, bird


def regions(frame,links,plant,bird):
    rng = np.random.default_rng(20261204)
    by_region, results, snapshots = {}, [], {}
    supported=set(bird.index).intersection(*(x.index for x in plant))
    def cell(c):
        return c[0]*100+c[1]
    for region in sorted({r["continent"] for r in frame}):
        rows=[r for r in frame if r["continent"]==region and {cell(r["a"]),cell(r["b"])}<=supported]
        if not rows:
            continue
        a,b=([cell(r[k]) for r in rows] for k in ("a","b"))
        cells=sorted(set(a+b))
        before=plant[0].loc[cells]
        spp=before.columns[before.sum()>0]
        bs=bird.loc[cells].sum()
        pairs=links[links.plant.isin(spp)&links.bird.isin(bs[bs>0].index)]
        adj=pd.crosstab(pairs.plant,pairs.bird).gt(0)
        if len(adj)<6:
            continue
        bp=bird.loc[a,adj.columns].to_numpy()*bird.loc[b,adj.columns].to_numpy()
        x=bp@adj.div(adj.sum(axis=1),axis=0).to_numpy().T
        def shared(d):
            d=d.reindex(columns=adj.index,fill_value=0)
            return d.loc[a].to_numpy()*d.loc[b].to_numpy()
        pre,y1,y2=map(shared,plant[:3])
        block_counts=Counter(tuple(r["block"]) for r in rows)
        weights=np.array([1/block_counts[tuple(r["block"])] for r in rows])
        def center(v):
            v=v-np.average(v,axis=0,weights=weights)
            return v-v.mean(axis=1,keepdims=True)
        x=center(x)
        pp=before[adj.index].to_numpy()
        lon,lat=np.radians([INVERSE.transform((c//100+.5)*200000-17400000,(c%100+.5)*200000-7400000) for c in cells]).T
        xyz=np.column_stack((np.cos(lat)*np.cos(lon),np.cos(lat)*np.sin(lon),np.sin(lat)))
        centroids=(pp.T@xyz)/pp.sum(axis=0)[:,None]
        groups=[]
        for idx in np.array_split(np.argsort(pp.mean(0),kind="stable"),max(1,min(10,len(adj)//6))):
            left=list(idx)
            while len(left)>=12:
                batch=sorted(left,key=lambda j:np.linalg.norm(centroids[j]-centroids[left[0]]))[:6]
                groups.append(batch)
                left=[v for v in left if v not in batch]
            groups.append(left)
        perms=[]
        for i in range(499):
            perm=np.arange(len(adj))
            for g in groups:
                perm[g]=rng.permutation(g)
            perms.append(perm)
        by_region[region]=dict(boundaries=len(rows),cells=len(cells),trees=len(adj),birds=len(adj.columns),links=int(adj.sum().sum()))
        endpoints=[("later_sharing",(y1+y2)/2),("change",(y1+y2)/2-pre),("new_persistent",(1-pre)*y1*y2)]
        if len(plant)==5:
            early1,early2=map(shared,plant[3:])
            endpoints.append(("symmetric_persistence_change",y1*y2-early1*early2))
        for label,measure in endpoints:
            y=center(measure)
            norm=np.linalg.norm(x,axis=1)*np.linalg.norm(y,axis=1)
            valid=norm>1e-14
            if not valid.any():
                continue
            actual=np.einsum("ij,ij->i",x,y)[valid]/norm[valid]
            null=np.stack([np.einsum("ij,ij->i",x[:,perm],y)[valid]/norm[valid] for perm in perms])
            v=weights[valid]
            avg=float(np.average(actual,weights=v))
            placebo=np.average(null,axis=1,weights=v)
            by_region[region][label]=dict(observed=avg,null=float(placebo.mean()),excess=float(avg-placebo.mean()),n=int(valid.sum()))
            snapshots[region,label]=avg-placebo
            results.extend(dict(r,endpoint=label,excess=float(value)) for r,value in zip(np.array(rows,dtype=object)[valid],actual-null.mean(0)))
    summary={}
    for label in ("later_sharing","change","new_persistent","symmetric_persistence_change"):
        subs={k[0]:v for k,v in snapshots.items() if k[1]==label}
        if not subs:
            continue
        diff=np.mean(list(subs.values()),axis=0)
        rr=[r for r in results if r["endpoint"]==label]
        summary[label]=dict(excess_equal_continent=float(diff.mean()),p_positive=(1+int((diff<=0).sum()))/500,
            leave_one_continent_out={k:float(np.mean([v for j,v in subs.items() if j!=k])) for k in subs},
            inactive_minus_active=safe_fit(rr,CONTROLS,"excess",{INACTIVE:1,ACTIVE:-1}),
            status_counts=dict(Counter(f"{int(r[ACTIVE])}/{int(r[INACTIVE])}" for r in rr)))
    return dict(regions=by_region,summary=summary),results


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("work",type=Path)
    p.add_argument("out",type=Path)
    a=p.parse_args()
    frame,links,plant,bird=inputs(a.work)
    report,rows=regions(frame,links,plant[:3],bird)
    paired,check_rows=regions(frame,links,plant,bird)
    report["same_effort_pre_post"]=paired
    rows.extend(r for r in check_rows if r["endpoint"]=="symmetric_persistence_change")
    a.out.write_text(json.dumps(report,indent=2,allow_nan=False),encoding="utf8")
    pd.DataFrame(rows)[["continent","block","a","b",ACTIVE,INACTIVE,"endpoint","excess"]].to_csv(a.out.with_suffix(".csv"),index=False)
