"""Measure the annual mapped vegetation on the exact axes used for tracking."""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import json
import math
from pathlib import Path
import sys

from analyze_belgian_rail_flights import DOCS, INV, axes

sys.path.insert(0,str(DOCS/"canopy_world"))
import land


def main(work):
    geo,_=axes(work)
    years=list(range(2017,2025))
    transects=defaultdict(list)
    jobs=defaultdict(set)
    for axis,lines in geo.items():
        for line in lines:
            n=math.ceil(line.length/100)
            for i in range(n):
                pos=(i+.5)*line.length/n
                a=line.interpolate(max(0,pos-20))
                b=line.interpolate(min(line.length,pos+20))
                m=line.interpolate(pos)
                dx,dy=b.x-a.x,b.y-a.y
                norm=math.hypot(dx,dy)
                pts=[tuple(round(v,7) for v in INV.transform(m.x-t*dy/norm,m.y+t*dx/norm))
                     for t in (0,-150,150)]
                transects[axis].append(pts)
                for y in years:
                    for p in pts:
                        jobs[land.address("esri",p,y)].add(p)
    land.CACHE=work
    (work/"pixels").mkdir(exist_ok=True)
    with ThreadPoolExecutor(4) as ex:
        data=dict(ex.map(land.sample_job,jobs.items()))
    out={}
    for axis,rows in transects.items():
        yearly=defaultdict(Counter)
        baseline=strict=transitions=0
        for pts in rows:
            observed=[]
            for y in years:
                v=[data[land.address("esri",p,y)][p] for p in pts]
                if any(x not in (1,2,4,5,7,8,9,10,11) for x in v):
                    v=[None]*3
                observed.append(v)
                yearly[y]["available"]+=int(v[0] is not None)
                for name,classes in (("tree",{2}),("open",{5,8,11}),("built",{7})):
                    yearly[y][name]+=int(v[0] in classes)
                yearly[y]["both_forest_central_open"]+=int(v[0] in (5,8,11) and v[1:]==[2,2])
            start=all(r[0] in (5,8,11) for r in observed[:2])
            initial_edges=start and all(r[1:]==[2,2] for r in observed[:2])
            baseline+=initial_edges
            strict+=initial_edges and all(r==[2,2,2] for r in observed[-2:])
            transitions+=start and all(r[0]==2 for r in observed[-2:])
        out[axis]=dict(transects=len(rows),annual=yearly,initial_two_year_forest_open=baseline,
                       strict_tree_closure=strict,central_open_to_tree=transitions)
    result=dict(years=years,urls=sorted(data),axes=out)
    (DOCS/"tracked_gull_habitat.json").write_text(json.dumps(result,indent=2),encoding="utf8")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("work",type=Path)
    main(p.parse_args().work)
