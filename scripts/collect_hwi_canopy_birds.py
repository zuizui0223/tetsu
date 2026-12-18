"""Recover species-level bird records after the 2023–24 mapped tree-cover transition."""
import argparse
import csv
import hashlib
import json
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd
import requests
from pyproj import Geod, Transformer
from requests.adapters import HTTPAdapter
from shapely.geometry import LineString, Point
from urllib3.util.retry import Retry

from hwi_directional_sources import sha


API = "https://api.gbif.org/v1/occurrence/search"
EOD = "4fa7b334-ce0d-4e88-aaae-2e0c138d049e"
BIRDATA = "4bf1cca8-832c-4891-9e17-7e7a65b7cc81"
FIELDS = ("key", "datasetKey", "eventID", "eventDate", "taxonRank", "species",
          "speciesKey", "occurrenceStatus", "basisOfRecord", "decimalLongitude",
          "decimalLatitude", "coordinateUncertaintyInMeters", "dataGeneralizations",
          "informationWithheld", "samplingProtocol", "issues", "recordedBy")


def fetch(item, cache, year=2025, dataset=None):
    route, index, segment = item
    lon, lat = zip(*segment["centers"])
    query = dict(taxonKey=212, year=year, hasCoordinate="true", hasGeospatialIssue="false",
                 decimalLongitude=f"{min(lon)-0.02:.5f},{max(lon)+0.02:.5f}",
                 decimalLatitude=f"{min(lat)-0.013:.5f},{max(lat)+0.013:.5f}")
    if dataset:
        query["datasetKey"] = dataset
    name = hashlib.sha256(json.dumps(query, sort_keys=True).encode()).hexdigest()[:18]
    dest = cache / (name + ".json")
    if not dest.exists():
        session = requests.Session()
        session.mount("https://", HTTPAdapter(max_retries=Retry(total=5, backoff_factor=1,
                      status_forcelist=(429, 500, 502, 503, 504))))
        rows = []
        while True:
            resp = session.get(API, params={**query, "offset":len(rows), "limit":300}, timeout=60)
            resp.raise_for_status()
            page = resp.json()
            rows.extend({k:r.get(k) for k in FIELDS} for r in page["results"])
            if page["endOfRecords"]:
                break
        if len(rows) != page["count"] or len({r["key"] for r in rows}) != len(rows):
            raise ValueError(f"Incomplete source for {route} {index}")
        dest.write_text(json.dumps(sorted(rows, key=lambda r:r["key"]), sort_keys=True), encoding="utf8")
    rows = json.loads(dest.read_bytes())
    proj = Transformer.from_crs(4326, 32701 + int((lon[0]+180)//6), always_xy=True)
    line = LineString(zip(*proj.transform(lon, lat)))
    selected = []
    for row in rows:
        if (row["occurrenceStatus"] not in ("PRESENT", "DETECTED")
                or row["basisOfRecord"] not in ("HUMAN_OBSERVATION", "MACHINE_OBSERVATION", "OBSERVATION")
                or row["taxonRank"] not in ("SPECIES", "SUBSPECIES") or not row["species"]
                or row["dataGeneralizations"] or row["informationWithheld"]
                or len(row["eventDate"] or "") < 10):
            continue
        distance = line.distance(Point(*proj.transform(row["decimalLongitude"], row["decimalLatitude"])))
        if distance <= 1000 and (row["coordinateUncertaintyInMeters"] or 0) <= 1000:
            selected.append((distance, row))
    return route, index, dict(query=query, fields_sha256=sha(dest), searched=len(rows)), selected


def event_rows(route, observations, hwi):
    groups = defaultdict(list)
    for d,i,r in observations:
        if r["eventID"] and r["datasetKey"] in (EOD,BIRDATA):
            groups[r["datasetKey"],r["eventID"],r["eventDate"][:10]].append((d,i,r))
    result = []
    for (src,eid,date), group in sorted(groups.items()):
        sp = sorted({r["species"] for _,_,r in group})
        distances = [d for d,_,_ in group]
        positions = {(r["decimalLongitude"],r["decimalLatitude"]) for _,_,r in group}
        site = site_id(next(iter(positions))) if len(positions)==1 else ""
        result.append(dict(route=route,source="eBird" if src==EOD else "Birdata",
                           event=eid,date=date,site=site,min_m=round(min(distances),1),
                           max_m=round(max(distances),1),reach=min(group, key=lambda v:v[0])[1],
                           protocol="|".join(sorted({r["samplingProtocol"] for _,_,r in group if r["samplingProtocol"]})),
                           n_species=len(sp),low=sum(hwi[s]<21 for s in sp if s in hwi),
                           high=sum(hwi[s]>=21 for s in sp if s in hwi),species="|".join(sp)))
    return result


def site_id(point):
    return hashlib.sha256(str([point]).encode()).hexdigest()[:12]


def nearby_surveys(old, after, points):
    """Mutual nearest 500 m area-search centres, with at most 50 m displacement."""
    def anchors(events):
        return sorted({e["site"] for e in events if e["site"] and e["protocol"]=="500m area search"})
    before_sites,after_sites = anchors(old), anchors(after)
    geod = Geod(ellps="WGS84")
    dist = {(b,a):geod.inv(*points[b],*points[a])[2] for b in before_sites for a in after_sites}
    pairs = {}
    for (b,a),d in dist.items():
        if (d<=50 and all(d<dist[b,j] for j in after_sites if j!=a)
                and all(d<dist[i,a] for i in before_sites if i!=b)):
            pairs[b] = (a,d)
    return pairs


def observer_month_support(records, event_ids):
    return {(person.strip(),r["eventDate"][5:7]) for r in records if r["eventID"] in event_ids
            for person in (r["recordedBy"] or "").split("|") if person.strip()}


def write_rows(path, rows, fields):
    with path.open("w", encoding="utf8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def run(a):
    canopy = json.loads(a.reaches.read_bytes())
    if sha(a.avonet) != "eb645e83dddb40f1654a3e8d721998dbca76eff540231b7b809267c1e96f8d3e":
        raise ValueError("Unexpected AVONET edition")
    traits = pd.read_excel(a.avonet, sheet_name="AVONET1_BirdLife", usecols=["Species1","Hand-Wing.Index"]).dropna()
    if traits.Species1.duplicated().any():
        raise ValueError("Nonunique AVONET species")
    hwi = traits.set_index("Species1")["Hand-Wing.Index"].to_dict()
    jobs = [(route,i,seg) for route,r in canopy["routes"].items() for i,seg in enumerate(r["reaches"])]
    a.cache.mkdir(parents=True, exist_ok=True)
    a.out.mkdir(parents=True, exist_ok=True)
    selected = defaultdict(dict)
    bounds = {}
    with ThreadPoolExecutor(max_workers=4) as pool:
        for route, i, provenance, hits in pool.map(lambda item:fetch(item,a.cache), jobs):
            bounds[f"{route}/{i}"] = {**provenance, "retained_records":len(hits)}
            for d,r in hits:
                old = selected[route].get(r["key"])
                if old is None or d < old[0]:
                    selected[route][r["key"]] = (d,i,r)
    species = []
    events = []
    occurrences = []
    for route in sorted({key for key,_,_ in jobs}):
        by_sp = defaultdict(list)
        for gbif_id,(d,i,r) in sorted(selected[route].items()):
            by_sp[r["species"]].append((d,i,r))
            occurrences.append(dict(route=route,nearest_reach=i,gbif_id=gbif_id,dataset=r["datasetKey"],
                                    event=r["eventID"] if r["datasetKey"] in (EOD,BIRDATA) else "",
                                    date=r["eventDate"][:10],species=r["species"],species_key=r["speciesKey"],
                                    hwi=hwi.get(r["species"],""),distance_m=round(d,1),
                                    reported_uncertainty_m=r["coordinateUncertaintyInMeters"],
                                    protocol=r["samplingProtocol"]))
        for sp, group in sorted(by_sp.items()):
            d,i,r = min(group, key=lambda v:(v[0],v[2]["key"]))
            sources = sorted({s["datasetKey"] for _,_,s in group})
            species.append(dict(route=route,species=sp,hwi=hwi.get(sp,""),records=len(group),
                                min_distance_m=round(d,1),nearest_reach=i,nearest_gbif_id=r["key"],
                                nearest_uncertainty_m=r["coordinateUncertaintyInMeters"],
                                datasets="|".join(sources)))
        events.extend(event_rows(route,selected[route].values(),hwi))
    write_rows(a.out/"post_canopy_species.csv", species, list(species[0]))
    write_rows(a.out/"post_canopy_events.csv", events, list(events[0]))
    write_rows(a.out/"post_canopy_occurrences.csv",occurrences,list(occurrences[0]))
    # Check whether the most intensively surveyed route has the same published site
    # (and protocol, where supplied) during the two satellite-classed open years.
    reference = [j for j in jobs if j[0]=="AU_nsw"]
    if len(reference)!=1:
        raise ValueError("Expected one Australian reach")
    before = []
    common_sites = {}
    for src, dataset in (("eBird",EOD),("Birdata",BIRDATA)):
        route,idx,provenance,rows = fetch(reference[0],a.cache,"2017,2018",dataset)
        bounds[f"{route}/{idx}/pre/{src}"] = {**provenance, "retained_records":len(rows)}
        old = event_rows(route, [(d,idx,r) for d,r in rows],hwi)
        after = [e for e in events if e["route"]==route and e["source"]==src]
        before_sites = {(e["site"],e["protocol"]) for e in old if e["site"]}
        after_sites = {(e["site"],e["protocol"]) for e in after if e["site"]}
        common = before_sites & after_sites
        before.extend({**e,"match":"same published point","post_site":e["site"],"shift_m":0}
                      for e in old if (e["site"],e["protocol"]) in common)
        common_sites[src] = dict(before=len(before_sites),after=len(after_sites),overlap=len(common))
        if src=="eBird":
            overlaps = []
            for site,protocol in sorted(common):
                old_ids = {e["event"] for e in old if (e["site"],e["protocol"])==(site,protocol)}
                new_ids = {e["event"] for e in after if (e["site"],e["protocol"])==(site,protocol)}
                pre = observer_month_support([r for _,r in rows],old_ids)
                post = observer_month_support([r for _,_,r in selected[route].values()],new_ids)
                overlaps.append(dict(site=site,shared_observers=len({p for p,_ in pre} & {p for p,_ in post}),
                                     shared_observer_months=len(pre & post)))
            common_sites[src]["effort_overlap"] = overlaps
        if src=="Birdata":
            records = [r for _,r in rows] + [r for _,_,r in selected[route].values() if r["datasetKey"]==dataset]
            points = {(r["decimalLongitude"],r["decimalLatitude"]) for r in records}
            nearby = nearby_surveys(old,after,{site_id(p):p for p in points})
            common_sites[src]["mutual_nearest_within_50m"] = len(nearby)
            before.extend({**e,"match":"nearby 500m area search","post_site":nearby[e["site"]][0],
                           "shift_m":round(nearby[e["site"]][1],1)} for e in old
                          if e["site"] in nearby and e["protocol"]=="500m area search"
                          and (e["site"],e["protocol"]) not in common)
    write_rows(a.out/"post_canopy_matched_baseline.csv",before,[*events[0],"match","post_site","shift_m"])
    provenance = dict(canopy_sha256=sha(a.reaches),avonet_sha256=sha(a.avonet),queries=bounds,
                      year=2025,api=API,gbif_event_datasets={"eBird":EOD,"Birdata":BIRDATA},
                      australian_site_overlap=common_sites)
    (a.out/"post_canopy_sources.json").write_text(json.dumps(provenance,indent=2)+"\n",encoding="utf8")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("cache","reaches","avonet","out"):
        p.add_argument("--"+name,type=Path,required=True)
    run(p.parse_args())
