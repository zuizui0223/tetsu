"""Complement the individual-record sample with full-calendar vascular plant species inventories."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import statistics
import time

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry
from observations import API, HERE, REGIONS, YEARS, TF
from compare import traits, LABELS


def inventory(job,cache):
    (x,y),ys=job
    path=cache/("%s_%s_%s_%s.json"%((x,y)+ys))
    if path.exists():
        return job,json.loads(path.read_bytes())
    w,b=TF.transform(x*200000-17400000,y*200000-7400000)
    e,n=TF.transform((x+1)*200000-17400000,(y+1)*200000-7400000)
    p=dict(swlng=w,swlat=b,nelng=e,nelat=n,year=",".join(map(str,ys)),quality_grade="research",
           photos="true",acc_below=1001,taxon_id=211194,per_page=500,fields="count,taxon.id,taxon.name,taxon.rank")
    session=requests.Session()
    session.mount("https://",HTTPAdapter(max_retries=Retry(total=4,backoff_factor=2,status_forcelist=[429,500,502,503,504])))
    page=0
    ids=set()
    names=set()
    while True:
        page+=1
        r=session.get(API+"/species_counts",params=dict(p,page=page),timeout=70)
        r.raise_for_status()
        d=r.json()
        for rec in d["results"]:
            t=rec["taxon"]
            assert t["id"] not in ids
            ids.add(t["id"])
            if t["rank"] in ("species","subspecies","variety","form"):
                names.add(" ".join(t["name"].lower().split()[:2]))
        if len(ids)>=d["total_results"]:
            assert len(ids)==d["total_results"]
            break
        assert d["results"]
        time.sleep(2)
    path.write_text(json.dumps(sorted(names)))
    return job,sorted(names)


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--cache",type=Path,required=True)
    args=ap.parse_args()
    folder=args.cache/"flora"
    folder.mkdir(exist_ok=True)
    traits_by_name=traits(args.cache)["plants"]
    jobs=[(cell,ys) for k,v in REGIONS.items() for cell in v for ys in YEARS[k[:2]]]
    with ThreadPoolExecutor(3) as ex:
        raw=dict(ex.map(lambda job:inventory(job,folder),jobs))
    out={}
    for area in YEARS:
        result={}
        for role in ("stop","live"):
            periods={}
            for label,ys in zip(LABELS,YEARS[area]):
                cells=[raw[c,ys] for c in REGIONS[area+"_"+role]]
                metrics={}
                for key,traits_map in traits_by_name.items():
                    vals=[[traits_map[n] for n in sp if n in traits_map] for sp in cells]
                    sufficient=all(len(v)>=20 and len(v)/len(c)>=.25 for v,c in zip(vals,cells))
                    metrics[key]=dict(known=list(map(len,vals)),supported=sufficient,
                                      mean=statistics.mean(map(statistics.mean,vals)) if sufficient else None)
                periods[label]=dict(species=list(map(len,cells)),traits=metrics)
            result[role]=periods
        diff={}
        for label in LABELS[1:]:
            diff[label]={}
            for k in traits_by_name:
                a,b,c,d=(result[role][l]["traits"][k]["mean"] for role in ("stop","live") for l in ("pre",label))
                diff[label][k]=(b-a)-(d-c) if None not in (a,b,c,d) else None
        out[area]=dict(**result,change_difference=diff)
    (HERE/"full_calendar_flora.json").write_text(json.dumps(out,indent=2))
