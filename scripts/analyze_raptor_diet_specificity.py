"""Compare bird- and mammal-eating raptors using lagged worldwide and BBS incidences."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
import requests

from analyze_bbs_rail_validation import presence, similarity
from analyze_macro_territorial_rail import ACTIVE, INACTIVE, BASE, load
from analyze_macro_territorial_contributions import bird_profiles
from analyze_seasonal_rail_resources import safe_fit

URL="https://raw.githubusercontent.com/jpdelong/OSPrey-database/V2/Diet%20diversity%20spectrum%20manuscript/raptor_ds_20.txt"
DOCS=Path(__file__).resolve().parents[1]/"docs/railway_edges"
GROUPS=("bird","mammal")


def classify(work):
    path=work/"raptor_macro/raptor_ds_20.txt"
    if not path.exists():
        path.parent.mkdir(exist_ok=True)
        r=requests.get(URL,timeout=60)
        r.raise_for_status()
        path.write_bytes(r.content)
    d=pd.read_csv(path)
    assert len(d)==d.DataSet.nunique()==2090
    assert d[["fBirds","fMamms"]].notna().all().all()
    by=d.groupby("Species").agg(bird=("fBirds","mean"),mammal=("fMamms","mean"),samples=("DataSet","size"))
    names={g:set(by.index[(by[g]>.5)&(by.samples>=2)]) for g in GROUPS}
    assert not names["bird"]&names["mammal"]
    return names,dict(url=URL,sha256=hashlib.sha256(path.read_bytes()).hexdigest(),samples=len(d),species=len(by),
                      names={k:sorted(v) for k,v in names.items()})


def photo_outcomes(rows,profiles):
    out=[]
    for r in rows:
        a,b=[c[0]*100+c[1] for c in (r["a"],r["b"])]
        row=dict(r)
        for low,name in ((True,"low"),(False,"high")):
            vals=[]
            for h in (0,1):
                left=profiles.get((a,0,h,low))
                right=profiles.get((b,0,1-h,low))
                if left and right:
                    vals.append(similarity(left[0],right[0]))
            if len(vals)==2:
                row[name]=np.mean(vals)
        if "low" in row and "high" in row:
            row["total"]=row["low"]-row["high"]
            out.append(row)
    return out


def bbs(rows,exclude,names,allowed):
    data=json.loads(gzip.decompress((DOCS/"bbs_cell_incidences.json.gz").read_bytes()))["rows"]
    probs={}
    rates={}
    for r in data:
        c=tuple(r["cell"])
        p=presence(r)
        if r["year"]==2023:
            count={**r["low"],**r["high"]}
            rates[c]={g:sum(count.get(s,0) for s in names[g])/r["routes"] for g in GROUPS}
            rates[c]["effort"]=r["routes"]
        else:
            probs[c,r["year"]]={g:{s:v for s,v in p[g].items() if s not in exclude and s in allowed} for g in ("low","high")}
    matched=[]
    for r in rows:
        a,b=tuple(r["a"]),tuple(r["b"])
        if any((c,y) not in probs for c in (a,b) for y in (2024,2025)):
            continue
        row=dict(r)
        for g in ("low","high"):
            row[g]=np.mean([similarity(probs[a,y][g],probs[b,y][g]) for y in (2024,2025)])
        row["total"]=row["low"]-row["high"]
        matched.append(row)
    return rates,matched


def design(rows,rates):
    out=[]
    for r in rows:
        a,b=tuple(r["a"]),tuple(r["b"])
        if not all(c in rates for c in (a,b)):
            continue
        row=dict(r)
        for g in GROUPS:
            row[g]=(rates[a][g]+rates[b][g])/.2
            for label,var in (("active",ACTIVE),("inactive",INACTIVE)):
                row[g+"_"+label]=row[g]*row[var]
        eff=np.log1p([rates[c]["effort"] for c in (a,b)])
        row.update(eff_mean=np.mean(eff),eff_gap=abs(eff[0]-eff[1]))
        out.append(row)
    return out


def models(rows,detail=False):
    fields=BASE+["eff_mean","eff_gap",*GROUPS]+[g+"_"+s for g in GROUPS for s in ("active","inactive")]
    terms={g:{g+"_active":1,g+"_inactive":-1} for g in GROUPS}
    terms["specificity"]=dict(terms["bird"],mammal_active=-1,mammal_inactive=1)
    out={}
    for y in ("total","low","high"):
        out[y]={g:safe_fit(rows,fields,y,term) for g,term in terms.items()}
    out["exposure_ranges"]={g:[min(r[g] for r in rows)*.1,max(r[g] for r in rows)*.1] for g in GROUPS}
    if detail:
        out["omit_continent"]={c:safe_fit([r for r in rows if r["continent"]!=c],fields,"total",terms["specificity"]) for c in sorted({r["continent"] for r in rows})}
    # Sparse regional replication: show only descriptive coefficients with a block deletion range.
    if "estimate" not in out["total"]["specificity"]:
        def coefficients(rr):
            df=pd.DataFrame(rr)
            blocks=df.block.map(tuple)
            m=df[fields+["total"]]
            mat=(m-m.groupby(blocks).transform("mean")).to_numpy()/np.sqrt(blocks.map(blocks.value_counts()).to_numpy()[:,None])
            x,y=mat[:,:-1],mat[:,-1]
            pinv=np.linalg.pinv(x,rcond=1e-9)
            vectors=np.array([[term.get(k,0) for k in fields] for term in terms.values()])
            if np.max(np.abs(vectors-vectors@pinv@x))>1e-6:
                return None
            return vectors@pinv@y
        bl={tuple(r["block"]) for r in rows}
        allcoef=coefficients(rows)
        vals=[v for b in bl if (v:=coefficients([r for r in rows if tuple(r["block"])!=b])) is not None]
        out["descriptive_only"]=dict(blocks=len(bl),active_varying=sum(len({r[ACTIVE] for r in rows if tuple(r["block"])==b})>1 for b in bl),
                                     estimates=dict(zip(terms,allcoef)) if allcoef is not None else None,
                                     estimable_deletions=len(vals),specificity_deletion_range=[min(v[2] for v in vals),max(v[2] for v in vals)] if vals else [])
    return out


def run(work):
    names,source=classify(work)
    db,frame,_=load(work)
    av=pd.read_excel(work/"bbs_replication/avonet_official.xlsx",sheet_name="AVONET1_BirdLife",usecols=["Species1","Family1"])
    exclude=set(av.loc[av.Family1.isin(["Accipitridae","Falconidae","Strigidae","Tytonidae"]),"Species1"]).union(*names.values())
    tax=pd.read_parquet(work/"season_macro/traits.parquet")
    pred=tax[tax.name.isin(exclude)][["taxon_id","name"]].copy()
    pred["diet"]=pred.name.map({s:g for g in GROUPS for s in names[g]})
    db.register("pred",pred)
    # Use species incidences per observer to match species incidences per BBS survey.
    n=db.sql("select cell,count(distinct observer) effort from birds where year=2023 group by cell having effort>=30").df().set_index("cell")
    counts=db.sql("""select cell,diet,count(*) incidences from (select distinct cell,observer,sp,diet
                  from birds join pred on sp=taxon_id where year=2023 and diet is not null) group by all""").df()
    n=n.join(counts.pivot(index="cell",columns="diet",values="incidences")).fillna(0)
    for g in GROUPS:
        n[g]/=n.effort
    rates={(c//100,c%100):r for c,r in n.to_dict("index").items()}
    photo=photo_outcomes(frame,bird_profiles(db,"0","year>=2024 and sp not in (select taxon_id from pred)"))
    allowed=set(db.sql("select distinct traits.name from panel join traits on panel.sp=traits.taxon_id").df().name)
    b_rates,b_rows=bbs(frame,exclude,names,allowed)
    common={tuple(map(tuple,(r["a"],r["b"]))) for r in design(b_rows,b_rates)}
    ident=lambda r:tuple(map(tuple,(r["a"],r["b"])))
    p_rows=design(photo,rates)
    common&={ident(r) for r in p_rows}
    b_both=[r for r in b_rows if ident(r) in common]
    source["observed_2023_photo_species"]={g:db.execute("select count(distinct sp) from birds join pred on sp=taxon_id where year=2023 and diet=?",[g]).fetchone()[0] for g in GROUPS}
    db.execute("alter table panel rename to annual_panel")
    db.execute("""create table panel as select cell,sp,half,birds.observer,year,
              traits."Hand-Wing.Index"<21 low, traits.strong from birds
              join traits on sp=taxon_id join ids on birds.observer=ids.observer where month between 5 and 7""")
    seasonal=design(photo_outcomes(frame,bird_profiles(db,"0","year>=2024 and sp not in (select taxon_id from pred)")),rates)
    aligned={ident(r) for r in seasonal}&common
    source["same_season_months"]=[5,6,7]
    return dict(source=source,common_breeding_window_photo=models([r for r in seasonal if ident(r) in aligned]),
                common_breeding_window_bbs=models(design([r for r in b_both if ident(r) in aligned],rates)),
                global_photo=models(p_rows,True),
                common_photo=models([r for r in p_rows if ident(r) in common]),
                common_photo_exposure_bbs_outcome=models(design(b_both,rates)),common_bbs_both=models(design(b_both,b_rates)))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("work",type=Path)
    p.add_argument("out",type=Path)
    a=p.parse_args()
    a.out.write_text(json.dumps(run(a.work),indent=2,allow_nan=False),encoding="utf8")
