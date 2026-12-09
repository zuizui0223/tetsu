"""Classify repeat open/wooded transects before reading community outcomes."""
import json
from pathlib import Path
from itertools import groupby
from routes import CACHE,HERE

def summarize(d):
    yy=d["years"]
    base=(2017,2018) if d["product"]=="esri" else ((d["stop"]-2,d["stop"]-1) if d["stop"] else (2000,2001))
    if not set(base)<=set(yy):return None
    rows=d["classes"]; ij=[yy.index(y) for y in base]
    selected=[i for i,r in enumerate(rows) if all(r[j]=="OFF" for j in ij)]
    indices=[int(p[0]) for p in d["positions"]]
    timeline=[]
    for j,y in enumerate(yy[:-1]):
        if y<=max(base) or (d["stop"] and y<=d["stop"]) or yy[j+1]!=y+1:continue
        good=[i for i in selected if all("?" not in rows[i][k] for k in (j,j+1))]
        closed=[indices[i] for i in good if rows[i][j:j+2]==["FFF","FFF"]]
        opens=sum(rows[i][j:j+2]==["OFF","OFF"] for i in good)
        runs=[list(g) for _,g in groupby(enumerate(closed),lambda v:v[1]-v[0])]
        run=max(runs,key=len,default=[])
        n=len(selected)
        timeline.append(dict(year=y,valid=len(good),closed=len(closed),open=opens,
                             largest_run=len(run),run_first=run[0][1] if run else None,
                             closed_majority=n>=5 and len(closed)>=n*.5,
                             open_majority=n>=5 and opens>=n*.8,
                             local_patch=len(run)>=3))
    return dict(route=d["key"],source=d["product"],stop=d["stop"],pair=d["pair"],n=d["n"],
                cell_km=d["cell_km"],baseline=base,baseline_open_flanked=len(selected),
                years=timeline)

if __name__=="__main__":
    out=[]
    for p in sorted([*CACHE.glob("*_esri.json"),*CACHE.glob("*_glc.json")]):
        v=summarize(json.loads(p.read_bytes()))
        if v:
            out.append(v)
            print(v["route"],v["source"],v["baseline_open_flanked"],[(r["year"],r["closed"],r["largest_run"],r["open"]) for r in v["years"]])
    (HERE/"exposures.json").write_text(json.dumps(out,indent=1))
