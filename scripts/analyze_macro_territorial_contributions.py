"""Decompose sharing by territorial class without requiring four rich assemblages."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import hypergeom

from analyze_macro_territorial_rail import ACTIVE, INACTIVE, BASE, load, latitude, safe_fit


def bird_profiles(db, dim, subset):
    sql=f"""with spp as (select cell,{dim} period,half,low,strong,sp,count(*) n from panel
              where {subset} group by all),
            effort as (select cell,{dim} period,half,low,count(distinct observer) observers
              from panel where {subset} group by all)
            select cell,period,half,low,list(sp order by sp),list(strong order by sp),list(n order by sp)
            from spp join effort using(cell,period,half,low) where observers>=3
            group by all having sum(n)>=15 and count(*)>=5"""
    profiles={}
    for cell,s,h,low,sp,strong,n in db.sql(sql).fetchall():
        p=hypergeom.sf(0,sum(n),n,15)
        profiles[cell,s,h,low]=(dict(zip(sp,p)),set(np.array(sp)[strong]),p.sum())
    return profiles


def score(frame,profiles,s):
    rows=[]
    for r in frame:
        cell=[100*r[k][0]+r[k][1] for k in ("a","b")]
        groups=[]
        for low in (True,False):
            contributions=[]
            for h in (0,1):
                a=profiles.get((cell[0],s,h,low))
                b=profiles.get((cell[1],s,1-h,low))
                if a is None or b is None:
                    break
                p,strong,n=a
                q,_,m=b
                intersect={i:p[i]*q[i] for i in p.keys() & q.keys()}
                total=sum(intersect.values())
                den=n+m-total
                sc=sum(v for k,v in intersect.items() if k in strong)
                contributions.append([sc/den,(total-sc)/den])
            if len(contributions)==2:
                groups.append(np.mean(contributions,axis=0))
        if len(groups)==2:
            strong,other=groups[0]-groups[1]
            rows.append(dict(r,strong=strong,other=other,total=strong+other,difference=strong-other))
    return rows


def fits(rows):
    return {k:safe_fit(rows,BASE,k,{ACTIVE:1,INACTIVE:-1}) for k in ("total","strong","other","difference")}


def predators(work,db,frame,global_proxy=False):
    keys=["Scientific_Name","Family","Prey_Class"]
    diet=pd.concat([pd.read_csv(f,sep="\t",encoding="latin1",usecols=keys,low_memory=False)
                    for f in sorted((work/"bbs_replication").glob("AvianDietDatabase*48c75a5.txt"))])
    families={"Accipitridae","Falconidae","Strigidae","Tytonidae"}
    names=set(diet.loc[diet.Prey_Class.eq("Aves") & diet.Family.isin(families),"Scientific_Name"])
    tax=pd.read_parquet(work/"season_macro/traits.parquet")
    if global_proxy:
        avonet=pd.read_excel(work/"bbs_replication/avonet_official.xlsx",sheet_name="AVONET1_BirdLife",
                             usecols=["Species1","Family1","Trophic.Niche"])
        names=set(avonet.loc[avonet.Family1.isin(families)&avonet["Trophic.Niche"].eq("Vertivore"),"Species1"])
        if not names:
            raise ValueError(str(avonet["Trophic.Niche"].value_counts()))
    pred=tax[tax.name.isin(names)][["taxon_id","name"]]
    db.register("pred",pred)
    # Separate exposure and response years and exclude proxy taxa from the response.
    exp=db.sql("""select cell,count(distinct observer) n,count(distinct case when sp in
        (select taxon_id from pred) then observer end) detected from birds where year=2023 group by cell having n>=30""").df().set_index("cell")
    q=bird_profiles(db,"0","year>=2024 and sp not in (select taxon_id from pred)")
    rows=score([r for r in frame if global_proxy or r["continent"]=="North America"],q,0)
    keep=[]
    for r in rows:
        cells=[100*r[k][0]+r[k][1] for k in ("a","b")]
        if any(c not in exp.index for c in cells):
            continue
        d=exp.loc[cells]
        proxy=float((d.detected/d.n).mean())
        r.update(proxy=proxy/.1,proxy_active=proxy/.1*r[ACTIVE],proxy_inactive=proxy/.1*r[INACTIVE],
                 mean_effort=float(np.log1p(d.n).mean()),diff_effort=float(abs(np.diff(np.log1p(d.n))[0])))
        keep.append(r)
    result=safe_fit(keep,BASE+["proxy","proxy_active","proxy_inactive","mean_effort","diff_effort"],"total",{"proxy_active":1,"proxy_inactive":-1})
    omit={}
    if global_proxy:
        for c in sorted({r["continent"] for r in keep}):
            subset=[r for r in keep if r["continent"]!=c]
            omit[c]=safe_fit(subset,BASE+["proxy","proxy_active","proxy_inactive","mean_effort","diff_effort"],"total",{"proxy_active":1,"proxy_inactive":-1})
    return dict(taxa=sorted(pred.name),metric=result,leave_continent_out=omit,proxy_range=[min(r["proxy"] for r in keep)/10,max(r["proxy"] for r in keep)/10])


def main(work):
    db,frame,_=load(work)
    annual=score(frame,bird_profiles(db,"0","true"),0)
    season=bird_profiles(db,"season","true")
    temperate=[r for r in frame if all(abs(latitude(r[k]))>=23.44 for k in ("a","b"))]
    autumn={(tuple(r["a"]),tuple(r["b"])):r for r in score(temperate,season,2)}
    changes=[]
    for r in score(temperate,season,0):
        k=tuple(r["a"]),tuple(r["b"])
        if k in autumn:
            changes.append(dict(r,**{v:r[v]-autumn[k][v] for v in ("total","strong","other","difference")}))
    for r in annual:
        op=(.5-r["mean_tree_consensus_fullcell"])/.1
        r.update(open_active=op*r[ACTIVE],open_inactive=op*r[INACTIVE])
    omit={c:fits([r for r in annual if r["continent"]!=c]) for c in sorted({r["continent"] for r in annual})}
    return dict(annual=fits(annual),annual_leave_continent_out=omit,spring_minus_autumn=fits(changes),
                openness=safe_fit(annual,BASE+["open_active","open_inactive"],"total",{"open_active":1,"open_inactive":-1}),
                north_american_predator_proxy=predators(work,db,frame),
                global_vertebrate_eating_raptor_proxy=predators(work,db,frame,True))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("work",type=Path)
    p.add_argument("out",type=Path)
    a=p.parse_args()
    a.out.write_text(json.dumps(main(a.work),indent=2,allow_nan=False),encoding="utf8")
