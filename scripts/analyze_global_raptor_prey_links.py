"""Test species-level diet links on the original global railway-boundary panel."""
import argparse
from collections import Counter
from io import BytesIO
import hashlib
import json
from pathlib import Path
from zipfile import ZipFile

import duckdb
import numpy as np
import pandas as pd
from scipy.stats import hypergeom

from analyze_macro_territorial_rail import BASE, ACTIVE, INACTIVE, halves, safe_fit
from analyze_seasonal_rail_resources import INVERSE


def links_from_archive(work):
    with ZipFile(work/"raptor_macro/osprey.zip") as z:
        raw=z.read(next(n for n in z.namelist() if n.endswith("OSPreydatabase_11_13_23.xlsx")))
    meta=pd.read_excel(BytesIO(raw),sheet_name="Meta data",usecols=[0,8]).dropna()
    meta.columns=["dataset","continent"]
    meta.continent=meta.continent.str.strip().replace({"Australia":"Oceania"})
    diet=pd.read_excel(BytesIO(raw),sheet_name="Diets",usecols=[0,2,3,4,7,8])
    diet.columns=["dataset","pred","level","cl","prey","n"]
    diet=diet[diet.level.eq("Species")&diet.cl.eq("Aves")&pd.to_numeric(diet.n,errors="coerce").gt(0)]
    diet=diet.dropna(subset=["pred","prey"]).merge(meta,on="dataset",validate="many_to_one")
    diet.pred=diet.pred.str.strip()
    diet.prey=diet.prey.str.strip()
    return diet,hashlib.sha256(raw).hexdigest()


def observations(work):
    db=duckdb.connect()
    db.read_parquet(str(work/"season_macro/birds.parquet")).create_view("obs")
    db.read_parquet(str(work/"season_macro/traits.parquet")).create_view("traits")
    ids=db.sql("select distinct observer from obs").df()
    ids["h"]=ids.observer.map(halves)
    db.register("halves",ids)
    tab=db.sql("""select cell,year,h,name,count(*) n,count(distinct observer) observers
                 from obs join halves using(observer) join traits on taxon_id=sp group by all""").df()
    den=db.sql("select cell,year,h,count(distinct observer) effort from obs join halves using(observer) group by all").df()
    traits=db.sql('select name, avg("Hand-Wing.Index") hwi from traits group by name').df().set_index("name").hwi
    return tab,den,traits


def regional_scores(frame,links,tab,den,traits,regional=True,later_only=False):
    rows=[]
    audit={}
    rng=np.random.default_rng(20261205)
    for region in sorted({r["continent"] for r in frame}):
        rr=[r for r in frame if r["continent"]==region]
        ends=lambda r:[c[0]*100+c[1] for c in (r["a"],r["b"])]
        cells=sorted({c for r in rr for c in ends(r)})
        local=tab[tab.cell.isin(cells)]
        total=local.groupby(["cell","year","h"]).n.sum()
        effort=den[den.cell.isin(cells)].set_index(["cell","year","h"]).effort
        good={c for c in cells if all(total.get((c,y,h),0)>=50 and effort.get((c,y,h),0)>=10 for y in (2023,2024,2025) for h in (0,1))}
        rr=[r for r in rr if set(ends(r))<=good]
        if not rr:
            continue
        cells=sorted({c for r in rr for c in ends(r)})
        ci={c:i for i,c in enumerate(cells)}
        a,b=np.array([[ci[c] for c in ends(r)] for r in rr]).T
        diets=links[links.continent.eq(region)] if regional else links
        # Remove all raptors in the diet archive from the response.
        baseline=set(local[local.year.eq(2023)&local.cell.isin(cells)].name)
        pairs=diets[diets.pred.isin(baseline)&diets.prey.isin(baseline-set(links.pred))].drop_duplicates(["pred","prey"])
        counts=Counter(tuple(r["block"]) for r in rr)
        weight=np.array([1/counts[tuple(r["block"])] for r in rr])
        report=dict(candidate_boundaries=len(rr),samples=int(diets.dataset.nunique()))
        audit[region]=report
        guild_values={}
        for low in (True,False):
            pp=pairs[pairs.prey.isin(traits[(traits<21 if low else traits>=21)].index)]
            if pp.prey.nunique()<10:
                continue
            adj=pd.crosstab(pp.pred,pp.prey).gt(0)
            # Each reported predator contributes equally to a prey species' local index.
            adj=adj/adj.sum()
            def table(y,h,sp,col):
                grp=local[local.year.eq(y)&local.h.eq(h)&local.name.isin(sp)]
                return grp.pivot_table(index="cell",columns="name",values=col,aggfunc="sum").reindex(index=cells,columns=sp).fillna(0).to_numpy()
            xp=[]
            yp=[]
            spatial=[]
            for h in (0,1):
                raw=table(2023,h,adj.index,"observers")
                pred=raw/np.array([effort[c,2023,h] for c in cells])[:,None]
                xp.append(((pred[a]+pred[b])/2)@adj.to_numpy())
                prob=[]
                for year in (2023,2024,2025):
                    n=table(year,1-h,adj.columns,"n")
                    N=np.array([total[c,year,1-h] for c in cells])[:,None]
                    pr=hypergeom.sf(0,N,n,50)
                    prob.append(pr[a]*pr[b])
                    if year==2023:
                        spatial.append(pr)
                yp.append(prob[2]-prob[1] if later_only else (prob[1]+prob[2])/2-prob[0])
            prev=np.mean(spatial,axis=0)
            lon,lat=np.radians([INVERSE.transform((c//100+.5)*200000-17400000,(c%100+.5)*200000-7400000) for c in cells]).T
            xyz=np.column_stack([np.cos(lat)*np.cos(lon),np.cos(lat)*np.sin(lon),np.sin(lat)])
            cent=prev.T@xyz/prev.sum(0)[:,None]
            order=np.argsort(prev.mean(0),kind="stable")
            bins=[]
            for ids in np.array_split(order,max(1,len(order)//12)):
                remain=list(ids)
                while len(remain)>=10:
                    group=sorted(remain,key=lambda j:np.linalg.norm(cent[j]-cent[remain[0]]))[:5]
                    bins.append(group)
                    remain=[j for j in remain if j not in group]
                bins.append(remain)
            def center(v):
                v=v-np.average(v,axis=0,weights=weight)
                return v-v.mean(axis=1,keepdims=True)
            xs=list(map(center,xp))
            ys=list(map(center,yp))
            norms=[np.linalg.norm(x,axis=1)*np.linalg.norm(y,axis=1) for x,y in zip(xs,ys)]
            valid=np.minimum(*norms)>1e-12
            def score(perm):
                return np.mean([np.einsum("ij,ij->i",x[:,perm],y)[valid]/norm[valid] for x,y,norm in zip(xs,ys,norms)],axis=0)
            real=score(np.arange(len(order)))
            null=np.zeros_like(real)
            null_region=[]
            for _ in range(499):
                perm=np.arange(len(order))
                for group in bins:
                    perm[group]=rng.permutation(group)
                sim=score(perm)
                null+=sim/499
                null_region.append(float(np.average(sim,weights=weight[valid])))
            values=np.full(len(rr),np.nan)
            values[valid]=real-null
            guild_values[low]=values
            report["low" if low else "high"]=dict(prey_species=len(order),predators=len(adj),links=len(pp),boundaries=int(valid.sum()),excess=float(np.average(real-null,weights=weight[valid])),p_negative=(1+sum(n<=np.average(real,weights=weight[valid]) for n in null_region))/500)
        if len(guild_values)==2:
            for r,l,h in zip(rr,guild_values[True],guild_values[False]):
                if np.isfinite(l+h):
                    rows.append(dict(r,low=l,high=h,difference=l-h))
    return audit,rows


def run(work):
    links,sha=links_from_archive(work)
    tab,den,traits=observations(work)
    with ZipFile(work/"plant_bird_bridge/bird537.zip") as z:
        frame=json.loads(z.read(z.namelist()[0]))["years"]["2023"]
    result=dict(diet_file_sha256=sha,original_avian_links=len(links.drop_duplicates(["pred","prey"])),datasets_with_named_avian_prey=links.dataset.nunique())
    for name,regional,later in (("same_continent",True,False),("worldwide_transfer",False,False),("post_only",True,True)):
        audit,rows=regional_scores(frame,links,tab,den,traits,regional,later)
        term={ACTIVE:1,INACTIVE:-1}
        assert len({(tuple(r["a"]),tuple(r["b"])) for r in rows})==len(rows)
        result[name]=dict(regions=audit,rail_contrast={k:safe_fit(rows,BASE,k,term) for k in ("low","high","difference")},omit_continent={c:safe_fit([r for r in rows if r["continent"]!=c],BASE,"difference",term) for c in audit})
    return result


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("work",type=Path)
    p.add_argument("out",type=Path)
    a=p.parse_args()
    a.out.write_text(json.dumps(run(a.work),indent=2,allow_nan=False),encoding="utf8")
