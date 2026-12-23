"""Rail-status contrasts by territoriality, landscape cover and year-to-year recurrence."""
import argparse
import hashlib
import json
from collections import defaultdict
from pathlib import Path
from zipfile import ZipFile

import duckdb
import numpy as np
import pandas as pd
from scipy.stats import hypergeom

from analyze_seasonal_rail_resources import ACTIVE, INACTIVE, halves, latitude, safe_fit

BASE=[ACTIVE,INACTIVE,"horizontal","mean_tree_consensus_fullcell","diff_tree_consensus_fullcell",
      "mean_bio1","diff_bio1","mean_log_road_density","mean_log_population_density",
      "mean_log_active_normal","mean_log_inactive_normal"]


def load(work):
    path=work/"edge_band_hwi/sheard.xlsx"
    blob=path.read_bytes()
    assert hashlib.sha1(b"blob "+str(len(blob)).encode()+b"\0"+blob).hexdigest()=="50c244a773a5ba26193b3eb2e3d3495e32282111"
    lookup=defaultdict(set)
    for first,second,flag in pd.read_excel(path,sheet_name="speciesdata",keep_default_na=False)[["Species name","IUCN name","Territoriality"]].itertuples(index=False,name=None):
        label=flag.strip().lower()
        if label in {"strong","weak","none"}:
            for name in (first,second):
                lookup[name.replace("_"," ").strip().casefold()].add(label=="strong")
    traits=pd.read_parquet(work/"season_macro/traits.parquet")
    traits["strong"]=[next(iter(labels)) if len(labels)==1 else None for labels in (lookup[n.casefold()] for n in traits.name)]
    traits=traits.dropna(subset=["strong","Hand-Wing.Index"])
    assert traits.taxon_id.is_unique
    with ZipFile(work/"plant_bird_bridge/bird537.zip") as z:
        frame=json.loads(z.read(z.namelist()[0]))["years"]["2023"]
    db=duckdb.connect()
    db.register("traits",traits)
    db.read_parquet(str(work/"season_macro/birds.parquet")).create_view("birds")
    ids=db.sql("select distinct observer from birds").df()
    ids["half"]=ids.observer.map(halves)
    db.register("ids",ids)
    db.execute("""create table panel as select cell,year,((month%12)//3+3+case when cell%100<37 then 2 else 0 end)%4 season,
                 sp,observer,half,"Hand-Wing.Index"<21 low,strong from birds join ids using(observer) join traits on sp=taxon_id""")
    audit=db.sql("select count(*) n,count(distinct sp) species,count(distinct observer) observers from panel").df().iloc[0].astype(int).to_dict()
    return db,frame,audit


def profiles(db,dimension):
    q=f"""with counts as (select cell,{dimension} period,low,strong,half,sp,count(*) n from panel group by all),
          efforts as (select cell,{dimension} period,low,strong,half,count(distinct observer) obs from panel group by all)
          select cell,period,low,strong,half,list(sp order by sp) spp,list(n order by sp) nn
          from counts join efforts using(cell,period,low,strong,half) where obs>=3
          group by all having sum(n)>=15 and count(*)>=5"""
    result={}
    for cell,period,low,strong,half,sp,n in db.sql(q).fetchall():
        p=hypergeom.sf(0,sum(n),n,15)
        result[cell,period,low,strong,half]=(dict(zip(sp,p)),p.sum())
    return result


def jaccard(a,b):
    x,n=a
    y,m=b
    inter=sum(v*y.get(k,0) for k,v in x.items())
    return inter/(n+m-inter)


def metrics(r,prof,t,u,repeat=False):
    a,b=[100*r[k][0]+r[k][1] for k in ("a","b")]
    vals={}
    for low in (True,False):
        for strong in (True,False):
            def get(cell,period,h):
                return prof[cell,period,low,strong,h]
            try:
                across=np.mean([jaccard(get(c,t,h),get(d,u,1-h)) for c,d in [(a,b),(b,a)] for h in (0,1)])
                if repeat:
                    within=np.mean([jaccard(get(c,t,h),get(c,u,1-h)) for c in (a,b) for h in (0,1)])
                    across=within-across
            except KeyError:
                return None
            vals[low,strong]=across
    l,h=(vals[v,True]-vals[v,False] for v in (True,False))
    return dict(low_territory=l,high_territory=h,interaction=l-h,
                strong_hwi=vals[True,True]-vals[False,True],other_hwi=vals[True,False]-vals[False,False])


def evaluate(frame,profiles,periods,repeat=False):
    rows=[]
    for r in frame:
        scores=[metrics(r,profiles,t,u,repeat) for t,u in periods]
        if any(v is None for v in scores):
            continue
        mean={k:float(np.mean([v[k] for v in scores])) for k in scores[0]}
        rows.append(dict(r,**mean))
    return rows


def fit(rows):
    return {k:safe_fit(rows,BASE,k,{ACTIVE:1,INACTIVE:-1}) for k in
            ("strong_hwi","other_hwi","interaction","low_territory","high_territory")}


def main(work):
    db,frame,audit=load(work)
    pooled=profiles(db,"0")
    annual=evaluate(frame,pooled,[(0,0)])
    season=profiles(db,"season")
    temperate=[r for r in frame if all(abs(latitude(r[k]))>=23.44 for k in ("a","b"))]
    ss=[evaluate(temperate,season,[(s,s)]) for s in (0,2)]
    keys=lambda r:(tuple(r["a"]),tuple(r["b"]))
    autumn={keys(r):r for r in ss[1]}
    change=[dict(r,**{k:r[k]-autumn[keys(r)][k] for k in ("strong_hwi","other_hwi","interaction","low_territory","high_territory")}) for r in ss[0] if keys(r) in autumn]
    years=profiles(db,"year")
    repeated=evaluate(frame,years,[(2023,2024),(2024,2025)],True)
    for r in annual:
        opened=(1-r["mean_tree_consensus_fullcell"]-.5)/.1
        r["open_active"]=opened*r[ACTIVE]
        r["open_inactive"]=opened*r[INACTIVE]
        r["balanced_hwi"]=(r["strong_hwi"]+r["other_hwi"])/2
    mods=BASE+["open_active","open_inactive"]
    rail={ACTIVE:1,INACTIVE:-1}
    return dict(audit=audit,annual=fit(annual),spring_minus_autumn=fit(change),
                within_minus_neighbour_next_year=fit(repeated),
                descriptive_repeat_difference={k:float(pd.DataFrame(repeated).groupby(["continent",pd.Series([tuple(r["block"]) for r in repeated])])[k].mean().mean()) for k in ["low_territory","high_territory"]} if repeated else {},
                openness_per_ten_points=safe_fit(annual,mods,"balanced_hwi",{"open_active":1,"open_inactive":-1}),
                annual_leave_continent_out={c:safe_fit([r for r in annual if r["continent"]!=c],BASE,"interaction",rail) for c in sorted({r["continent"] for r in annual})})


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("work",type=Path)
    p.add_argument("out",type=Path)
    args=p.parse_args()
    args.out.write_text(json.dumps(main(args.work),indent=2,allow_nan=False),encoding="utf8")
