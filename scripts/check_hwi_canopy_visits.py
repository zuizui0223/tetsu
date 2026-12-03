"""Screen dated canopy candidates for repeat bird surveys, before using species lists."""
import argparse
import hashlib
import json
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from time import sleep

import requests
from pyproj import Transformer
from shapely.geometry import LineString, Point

from hwi_directional_sources import sha

EOD="4fa7b334-ce0d-4e88-aaae-2e0c138d049e"
REGIONAL={"AU_nsw":{"Birdata":"4bf1cca8-832c-4891-9e17-7e7a65b7cc81",
                    "NSW BioNet":"0645ccdb-e001-4ab0-9729-51f1755e007e"},
          "ZA_knysna":{"SABAP2":"906e6978-e292-4a8b-9c39-adf6bb0f3323"}}
API="https://api.gbif.org/v1/occurrence/search"


def get_pages(query,cache):
    key=hashlib.sha256(json.dumps(query,sort_keys=True).encode()).hexdigest()[:24]
    path=cache/(key+".json")
    if path.exists():
        return json.loads(path.read_bytes())
    items=[]; offset=0
    while True:
        for attempt in range(4):
            try:
                r=requests.get(API,params={**query,"limit":300,"offset":offset},timeout=60)
                r.raise_for_status();page=r.json();break
            except requests.RequestException:
                if attempt==3:
                    raise
                sleep(2**attempt)
        items.extend({k:s.get(k) for k in ("key","eventID","eventDate","recordedBy",
                     "decimalLongitude","decimalLatitude","samplingProtocol","sampleSizeValue")}
                     for s in page["results"])
        if page["endOfRecords"]:
            break
        offset+=300
    if len({s["key"] for s in items})!=len(items) or len(items)!=page["count"]:
        raise ValueError("Incomplete or changing GBIF query")
    path.write_text(json.dumps(items),encoding="utf8")
    return items


def check(item,cache):
    route,i,reach,dataset=item
    lons,lats=zip(*reach["centers"])
    query=dict(taxonKey=212,datasetKey=dataset,hasCoordinate="true",eventDate="2024-01-01,2025-12-31",
               decimalLongitude=f"{min(lons)-.02:.5f},{max(lons)+.02:.5f}",
               decimalLatitude=f"{min(lats)-.013:.5f},{max(lats)+.013:.5f}")
    pts=get_pages(query,cache)
    epsg=(32600 if lats[0]>0 else 32700)+int((lons[0]+180)//6)+1
    project=Transformer.from_crs(4326,epsg,always_xy=True)
    line=LineString(list(zip(*project.transform(lons,lats))))
    checklists=set();visits=defaultdict(set);missing=0;protocols=set();positions=set()
    for s in pts:
        xy=(s["decimalLongitude"],s["decimalLatitude"])
        if Point(*project.transform(*xy)).distance(line)>1000:
            continue
        positions.add(xy)
        date=(s["eventDate"] or "")[:10]
        checklists.add(s["eventID"])
        if s["samplingProtocol"]:protocols.add(s["samplingProtocol"])
        if not s["recordedBy"] or len(date)!=10:
            missing+=1;continue
        # Splitting shared submissions is permissive for this geographic upper bound.
        for observer in s["recordedBy"].split("|"):
            visits[date[:4],observer,xy].add(date)
    by_observer=defaultdict(set)
    for (year,observer,xy),dates in visits.items():
        if len(dates)>=2:
            by_observer[year,observer].add(xy)
    digest=hashlib.sha256(json.dumps(sorted(pts,key=lambda s:s["key"]),sort_keys=True).encode()).hexdigest()
    return dict(route=route,reach=i,gbif_query=query,record_fields_sha256=digest,records_in_rectangle=len(pts),
                distinct_lists_in_1km=len(checklists-{None}),missing_observer_or_date_records=missing,
                all_positions_in_1km=len(positions),distinct_positions=len({k[-1] for k in visits}),max_repeat_positions_one_observer_year=
                max(map(len,by_observer.values()),default=0),observer_years_with_three_repeat_positions=
                sum(len(v)>=3 for v in by_observer.values()),supplied_protocols=sorted(protocols))


def main(a):
    sources=json.loads(a.reaches.read_bytes())
    jobs=[(k,i,r,EOD) for k,v in sources["routes"].items() for i,r in enumerate(v["reaches"])]
    regional=[(k,i,r,dataset) for k,i,r,_ in jobs for dataset in REGIONAL.get(k,{}).values()]
    a.cache.mkdir(exist_ok=True,parents=True)
    with ThreadPoolExecutor(max_workers=5) as pool:
        rows=list(pool.map(lambda job:check(job,a.cache),jobs))
        regional_rows=list(pool.map(lambda job:check(job,a.cache),regional))
    a.out.write_text(json.dumps(dict(reach_sha256=sha(a.reaches),dataset=EOD,rows=rows,
                          regional_sources=REGIONAL,regional_screens=regional_rows),indent=2)+"\n",encoding="utf8")
    print([(v["route"],v["distinct_lists_in_1km"],v["max_repeat_positions_one_observer_year"]) for v in rows])


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("reaches","cache","out"):
        p.add_argument("--"+k,type=Path,required=True)
    main(p.parse_args())
