"""Download complete Birdata occurrence pages around two Australian railway corridors."""
import argparse
import hashlib
import json
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import requests
from pyproj import Transformer
from requests.adapters import HTTPAdapter
from shapely.geometry import shape
from shapely.ops import substring, transform
from urllib3.util.retry import Retry

from collect_hwi_canopy_birds import API, BIRDATA, FIELDS


def get_lines(cache):
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"docs/railway_edges/canopy_world"))
    import routes
    routes.CACHE=cache
    key="AU_casino_kyogle"
    routes.ROUTES[key]=(0,routes.AU,"name='NORTH COAST RAILWAY'","152.85,-28.94,153.12,-28.54",
                        (153.043,-28.858),(153.003,-28.619))
    routes.ROUTES["AU_byron"]=(0,routes.AU,"name='CASINO MURWILLUMBAH RAILWAY'",
                "153.575,-28.647,153.619,-28.620",(153.5847032,-28.629415),(153.6112028,-28.6418124))
    lines={}
    for name in ("AU_nsw",key,"AU_byron"):
        dst=cache/(name+".geojson")
        if not dst.exists():
            dst.write_text(json.dumps(routes.route(name)),encoding="utf8")
        lines[name]=shape(json.loads(dst.read_bytes())["geometry"])
    return lines


def fetch(job,cache):
    key,part,period,bounds=job
    west,south,east,north=bounds
    q=dict(datasetKey=BIRDATA,taxonKey=212,year=period,hasCoordinate="true",hasGeospatialIssue="false",
           decimalLatitude=f"{south:.6f},{north:.6f}",decimalLongitude=f"{west:.6f},{east:.6f}")
    f=cache/(hashlib.sha256(json.dumps(q,sort_keys=True).encode()).hexdigest()[:18]+".json")
    if not f.exists():
        session=requests.Session()
        session.mount("https://",HTTPAdapter(max_retries=Retry(total=5,backoff_factor=1,
                      status_forcelist=(429,500,502,503,504))))
        rows=[]
        while True:
            r=session.get(API,params={**q,"offset":len(rows),"limit":300},timeout=60)
            r.raise_for_status()
            d=r.json()
            rows.extend({k:s.get(k) for k in FIELDS} for s in d["results"])
            if d["endOfRecords"]: break
        if len(rows)!=d["count"] or len(set(r["key"] for r in rows))!=len(rows):
            raise ValueError("Incomplete Birdata page sequence")
        f.write_text(json.dumps(rows),encoding="utf8")
    return dict(route=key,part=part,period=period,file=f.name,query=q,
                sha256=hashlib.sha256(f.read_bytes()).hexdigest())


def main(cache):
    cache.mkdir(exist_ok=True,parents=True)
    lines=get_lines(cache)
    t=Transformer.from_crs(4326,32756,always_xy=True)
    inv=Transformer.from_crs(32756,4326,always_xy=True)
    jobs=[]
    for key,line in lines.items():
        track=transform(t.transform,line)
        for pos in range(0,int(track.length)+1,5000):
            section=substring(track,pos,min(track.length,pos+5000))
            bounds=transform(inv.transform,section.buffer(1100)).bounds
            for period in ("2017,2018","2024,2025"):
                if key=="AU_byron" and period=="2017,2018":period="2018"
                jobs.append((key,pos,period,bounds))
    with ThreadPoolExecutor(max_workers=5) as pool:
        manifest=list(pool.map(lambda j:fetch(j,cache),jobs))
    (cache/"australia_queries.json").write_text(json.dumps(manifest,indent=2),encoding="utf8")
    print(len(manifest),"complete windows")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("cache",type=Path)
    main(p.parse_args().cache)
