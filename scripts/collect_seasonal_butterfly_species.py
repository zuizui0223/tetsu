"""Fetch species counts in local spring/autumn for the seven butterfly families."""
import argparse
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from build_plant_bird_butterfly import BASE,get,query
from analyze_seasonal_rail_resources import load_frame,latitude


def collect(job):
    cell,s,directory=job
    path=directory/f"{cell[0]}_{cell[1]}_{s}.json"
    north_spring=(s==0)==(latitude(cell)>0)
    params=dict(query(cell,"2023,2025"),month="3,5" if north_spring else "9,11")
    if path.exists() and json.loads(path.read_bytes())["query"]==params:
        return
    counts={}
    while True:
        data=get(BASE+"/occurrence/search",dict(params,facetOffset=len(counts)))
        batch=data["facets"][0]["counts"]
        if not batch:
            break
        for r in batch:
            assert r["name"] not in counts
            counts[r["name"]]=r["count"]
        if sum(counts.values())==data["count"]:
            break
    assert sum(counts.values())<=data["count"]
    path.write_text(json.dumps(dict(query=params,counts=counts,total=data["count"])))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("frame",type=Path)
    p.add_argument("out",type=Path)
    args=p.parse_args()
    args.out.mkdir(exist_ok=True,parents=True)
    rows,_=load_frame(args.frame)
    cells=sorted({tuple(r[k]) for r in rows for k in ("a","b")})
    with ThreadPoolExecutor(5) as pool:
        for i,_ in enumerate(pool.map(collect,((c,s,args.out) for c in cells for s in (0,2)))):
            if i%100==0:
                print(i,2*len(cells),flush=True)
