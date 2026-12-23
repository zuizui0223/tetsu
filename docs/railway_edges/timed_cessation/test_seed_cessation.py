"""Newly recorded woody taxa in matched railway landscapes after cessation."""
import argparse
from collections import defaultdict
import gzip
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd
from scipy.stats import hypergeom
from observations import HERE, REGIONS, YEARS
from host_larva_summary import axes
from cover import cell


def guilds(work):
    traits=pd.read_csv(work/"eudis.csv",sep=";")
    traits=traits[traits.Tree_or_Shrub.eq(1)].copy()
    traits["name"]=traits.Species_POWO.str.extract(r"^([A-Z][a-z-]+ [a-z][a-z-]+)\b")[0].str.lower()
    with ZipFile(work/"birds.zip") as z:
        key=next(k for k in z.namelist() if k.endswith("/networks_migration_seed_dispersal.csv"))
        links=pd.read_csv(z.open(key),sep=";")
    bird=set(links.loc[links.weight.gt(0),"plant"].str.lower().str.replace("_"," "))&set(traits.name)
    wind=set(traits.loc[traits.Anemochorous.eq(1)&traits.Endozoochorous.eq(0)&
        ~traits["Further clarification needed"].fillna("").str.contains("ANE|END"),"name"].dropna())-bird
    # Hirata et al. 2009 Table 1. Species-level monitoring collapses R. palmatus var. palmatus.
    japan={"maesa japonica","rubus buergeri","eurya japonica","callicarpa japonica",
           "celastrus orbiculatus","rubus palmatus"}
    return {"european_bird":bird,"wind":wind,"japanese_bird":japan}


def landscape(event,groups,cache):
    series={}
    for role in ("stop","live"):
        for c in REGIONS[event+"_"+role]:
            for phase,ys in enumerate(YEARS[event]):
                key="_".join(map(str,(*c,*ys)))+".json"
                series[role,c,phase]=json.loads((cache/key).read_bytes())["counts"]
    totals={k:sum(d.values()) for k,d in series.items()}
    depth=min(totals.values())
    pool=set().union(*series.values())
    result={"records":sum(totals.values()),"draw_per_cell_period":depth,"record_range":[depth,max(totals.values())],"guilds":{}}
    for label,group in groups.items():
        if event=="ES" and label=="japanese_bird":
            continue
        species=sorted(group&pool)
        item={"pool":species,"cell_periods":[]}
        outcomes=defaultdict(list)
        for role in ("stop","live"):
            for c in REGIONS[event+"_"+role]:
                ps=[]
                for phase in range(3):
                    d=series[role,c,phase]
                    n=np.array([d.get(s,0) for s in species],int)
                    N=totals[role,c,phase]
                    ps.append(hypergeom.sf(0,N,n,depth))
                    item["cell_periods"].append(dict(role=role,cell=c,phase=phase,total_records=N,
                         target_records=int(n.sum()),target_species=int((n>0).sum())))
                p0,p1,p2=ps
                for metric,probs in (("early",(1-p0)*p1),("late",(1-p0)*p2),
                        ("both_post",(1-p0)*p1*p2),("baseline_only",p0*(1-p1)*(1-p2))):
                    if len(species):
                        outcomes[role,metric].append(float(np.mean(probs)))
        item["contrasts"]={}
        for metric in ("early","late","both_post","baseline_only"):
            if outcomes["stop",metric] and outcomes["live",metric]:
                a,b=[float(np.mean(outcomes[role,metric])) for role in ("stop","live")]
                item["contrasts"][metric]=dict(stop=a,live=b,difference=a-b)
        result["guilds"][label]=item
    result["bird_minus_wind"]={}
    for label in ("european_bird","japanese_bird"):
        if label not in result["guilds"]:
            continue
        a,b=[result["guilds"][k]["contrasts"] for k in (label,"wind")]
        result["bird_minus_wind"][label]={k:a[k]["difference"]-b[k]["difference"] for k in a.keys()&b.keys()}
    return result



def before_service(groups,cache):
    periods=[(2017,2018),*YEARS["ES"]]
    data={(role,c,i):json.loads((cache/("_".join(map(str,(*c,*ys)))+".json")).read_bytes())["counts"]
          for role in ("stop","live") for c in REGIONS["ES_"+role] for i,ys in enumerate(periods)}
    n=min(sum(v.values()) for v in data.values())
    pool=set().union(*data.values())
    result={"draw":n,"periods":periods,"groups":{}}
    for group in ("european_bird","wind"):
        names=sorted(groups[group]&pool)
        effects={}
        for role in ("stop","live"):
            gains=[];losses=[]
            for c in REGIONS["ES_"+role]:
                probabilities=[]
                for i in range(4):
                    d=data[role,c,i]
                    probabilities.append(hypergeom.sf(0,sum(d.values()),[d.get(s,0) for s in names],n))
                a=np.array(probabilities[:-1]);b=np.array(probabilities[1:])
                gains.append(((1-a)*b).mean(axis=1))
                losses.append((a*(1-b)).mean(axis=1))
            effects[role]={"gains":np.mean(gains,axis=0).tolist(),"losses":np.mean(losses,axis=0).tolist()}
        result["groups"][group]=effects
    for outcome in ("gains","losses"):
        differences=[]
        for group in ("european_bird","wind"):
            d=result["groups"][group]
            differences.append(np.array(d["stop"][outcome])-d["live"][outcome])
        result[outcome+"_bird_minus_wind"]=(differences[0]-differences[1]).tolist()
    result["net_bird_minus_wind"]=(np.array(result["gains_bird_minus_wind"])-result["losses_bird_minus_wind"]).tolist()
    return result

def local(cache,groups):
    out={}
    for route,axis in axes().items():
        rows={}
        for path in sorted(cache.glob(route+"_*.json.gz")):
            for row in json.loads(gzip.decompress(path.read_bytes())):
                rows[row[0]]=row
        panel=defaultdict(lambda:defaultdict(set))
        for _,lon,lat,error,y,m,sp,_ in rows.values():
            if not sp or cell((lon,lat)) not in REGIONS[route]:
                continue
            phase=next((i for i,v in enumerate(YEARS[route[:2]]) if y in v),None)
            if phase is None:
                continue
            d,i=axis.tree.query(axis.tf.transform(lon,lat))
            if d+error+50>120:
                continue
            tile=tuple(np.floor(axis.tree.data[i]/1000).astype(int))
            panel[tile,(m-1)//3][phase].add(sp.lower())
        route_summary={}
        for post in (1,2):
            paired=[v for v in panel.values() if v.get(0) and v.get(post)]
            route_summary[post]=dict(revisited_tile_seasons=len(paired),guilds={
              k:dict(baseline=sum(len(v[0]&s) for v in paired),post=sum(len(v[post]&s) for v in paired),
                     newly_recorded=sum(len((v[post]-v[0])&s) for v in paired)) for k,s in groups.items()})
        out[route]=route_summary
    return out


if __name__=="__main__":
    p=argparse.ArgumentParser()
    for key in ("work","bands","out"):
        p.add_argument(key,type=Path)
    args=p.parse_args()
    groups=guilds(args.work)
    result={"landscapes":{k:landscape(k,groups,args.work/"period_counts") for k in YEARS},
            "ES_pre_service_check":before_service(groups,args.work/"period_counts"),"near_rail":local(args.bands,groups)}
    args.out.write_text(json.dumps(result,indent=2,allow_nan=False),encoding="utf8")
