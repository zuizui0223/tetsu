"""Audit line kilometres per grid cell, determine disjoint Japanese active comparisons."""
import argparse
from collections import defaultdict
import hashlib
import json
import math
from pathlib import Path
import zipfile
from shapely.geometry import box
from shapely.ops import transform
from pyproj import Transformer
from cover import cell, geometries
from observations import HERE, REGIONS, TF


def grid(path,key):
    rows=json.loads(next(path.glob("*.json")).read_bytes())[key]["200000"]
    return {(r["source_equal_area_grid_ix"],r["source_equal_area_grid_iy"]):r for r in rows}


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--work",type=Path,required=True)
    work=ap.parse_args().work
    t=grid(work/"macro_tree_dec","source_global_100km_200km_tree_consensus")
    land=grid(work/"macro_road_dec","source_global_GRIP4_road_density_by_grid")
    def env(c):
        return [t[c]["source_tree_consensus_area_m2"]/4e10,land[c]["source_GRIP4_land_fraction_of_cell"]]
    with zipfile.ZipFile(work/"japan_rail_temporal.zip") as z:
        fs=json.loads(z.read(next(n for n in z.namelist() if "UTF-8/N05-25_RailroadSection2.geojson" in n)))["features"]
    geoms=geometries(work)
    out={}
    for k,pp in REGIONS.items():
        g=geoms[k]
        tr=Transformer.from_crs(4326,32601+math.floor((g.centroid.x+180)/6),always_xy=True)
        lens=[]
        for x,y in pp:
            w,b=TF.transform(x*200000-17400000,y*200000-7400000)
            e,n=TF.transform((x+1)*200000-17400000,(y+1)*200000-7400000)
            lens.append(transform(tr.transform,g.intersection(box(w,b,e,n))).length/1000)
        out[k]=dict(cells=pp,tree_and_land=list(map(env,pp)),route_km_within_each_cell=lens)
    candidate_sets={}
    for series in ("JP","SK"):
        cand=defaultdict(set)
        for f in fs:
            p=f["properties"]
            start,end=int(p["N05_005b"]),int(p["N05_005e"])
            if series=="JP":
                if not (start<=2017 and end>=2023 and "北海道旅客鉄道" in p["N05_003"]):
                    continue
            elif not (start<=2016 and end>=2022 and "西日本旅客鉄道" in p["N05_003"] and "新幹線" not in p["N05_002"]):
                continue
            cells=list(map(cell,f["geometry"]["coordinates"]))
            for a,b in zip(cells,cells[1:]):
                edge=tuple(sorted([a,b]))
                if a==b: continue
                if series=="JP":
                    keep=edge[0][0]==edge[1][0] and edge[0][0] in (154,156) and (edge[0][1],edge[1][1])==(61,62)
                else:
                    keep=a[1]==b[1] and not set(edge)&{(150,57),(150,58),(151,57)} and math.dist(edge[0],(150,57))<=3 and min(env(a)[1],env(b)[1])>=.5
                if keep: cand[edge].add(p["N05_002"])
        target=REGIONS[series+"_stop"]
        ranked=sorted([(sum((a-b)**2 for c,u in zip(edge,target) for a,b in zip(env(c),env(u))),
                        edge,sorted(names)) for edge,names in cand.items()])
        assert ranked[0][1]==REGIONS[series+"_live"]
        candidate_sets[series]=ranked
    receipts={k:hashlib.sha256((work/k).read_bytes()).hexdigest() for k in ("japan_rail_temporal.zip","sp_macro_60294")}
    (HERE/"matching.json").write_text(json.dumps(dict(regions=out,japanese_candidates=candidate_sets,files=receipts),
                                                   indent=2,ensure_ascii=False),encoding="utf8")
