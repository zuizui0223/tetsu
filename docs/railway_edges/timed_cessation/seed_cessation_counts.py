"""Fetch vascular-plant species frequencies for the fixed 36 cell-periods."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import time
import requests
from observations import API, REGIONS, YEARS, TF


def fetch(job):
    cell,ys,folder=job
    path=folder/("_".join(map(str,(*cell,*ys)))+".json")
    if path.exists():
        return
    x,y=cell
    w,b=TF.transform(x*200000-17400000,y*200000-7400000)
    e,n=TF.transform((x+1)*200000-17400000,(y+1)*200000-7400000)
    params=dict(swlng=w,swlat=b,nelng=e,nelat=n,year=",".join(map(str,ys)),quality_grade="research",
                photos="true",acc_below=1001,taxon_id=211194,per_page=500,fields="count,taxon.id,taxon.name,taxon.rank")
    counts=Counter()
    ids=set()
    for page in range(1,100):
        for attempt in range(5):
            try:
                resp=requests.get(API+"/species_counts",params=dict(params,page=page),timeout=45)
                resp.raise_for_status()
                data=resp.json()
                break
            except requests.RequestException:
                if attempt==4:
                    raise
                time.sleep(3*2**attempt)
        for row in data["results"]:
            t=row["taxon"]
            assert t["id"] not in ids
            ids.add(t["id"])
            if t["rank"] in ("species","subspecies","variety","form"):
                counts[" ".join(t["name"].lower().split()[:2])]+=row["count"]
        if len(ids)==data["total_results"]:
            break
        assert data["results"]
        time.sleep(1)
    else:
        raise ValueError("incomplete inventory")
    path.write_text(json.dumps(dict(counts=counts,query=params)),encoding="utf8")


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("directory",type=Path)
    folder=p.parse_args().directory
    folder.mkdir(parents=True,exist_ok=True)
    jobs=[(c,ys,folder) for route,cells in REGIONS.items() for c in cells for ys in YEARS[route[:2]]]
    jobs.extend((c,(2017,2018),folder) for role in ("stop","live") for c in REGIONS["ES_"+role])
    with ThreadPoolExecutor(2) as pool:
        list(pool.map(fetch,jobs))
