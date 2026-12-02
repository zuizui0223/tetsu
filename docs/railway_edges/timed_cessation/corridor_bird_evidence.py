"""Supplementary all-bird screen in the predefined distance bands."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from datetime import date, timedelta
import gzip
import json
import math
from pathlib import Path
import time

from pyproj import Transformer
from host_larva_records import BASE, PHASES, get, jobs as source_jobs, path_for, query
from host_larva_summary import HERE, REGIONS, YEARS, axes

AXES = axes()
TO_CELL = Transformer.from_crs(4326, 6933, always_xy=True)
INAT = "https://api.inaturalist.org/v1/observations"
EBIRD = "4fa7b334-ce0d-4e88-aaae-2e0c138d049e"


def pages(params):
    rows = []
    while True:
        page = get(BASE+"/occurrence/search", dict(params, offset=len(rows), limit=100))
        if not rows:
            expected = page["count"]
        assert page["count"] == expected
        rows.extend(page["results"])
        if page["endOfRecords"]:
            break
        assert page["results"]
    assert len(rows) == expected == len({r["key"] for r in rows})
    return rows


def get_corridor(job):
    cache, route, phase, years = job
    path = cache/f"all_birds_{route}_{phase}.json.gz"
    if path.exists():
        return json.loads(gzip.decompress(path.read_bytes()))
    axis = AXES[route]
    lons, lats = axis.points.T
    p = query(REGIONS[route][0], ",".join(map(str, years)))
    del p["facet"], p["facetLimit"]
    p.update(decimalLongitude=f"{min(lons)-.04},{max(lons)+.04}",
             decimalLatitude=f"{min(lats)-.03},{max(lats)+.03}", month="4,7",
             taxonKey=212, coordinateUncertaintyInMeters="0,100")
    rows = pages(p)
    candidates = []
    for r in rows:
        xy = TO_CELL.transform(r["decimalLongitude"],r["decimalLatitude"])
        cell = (math.floor((xy[0]+17400000)/200000), math.floor((xy[1]+7400000)/200000))
        if cell not in REGIONS[route]:
            continue
        band, distance = axis.band(dict(lon=r["decimalLongitude"], lat=r["decimalLatitude"],
                                        error=r["coordinateUncertaintyInMeters"]))
        if band:
            candidates.append(dict(id=int(r["references"].rstrip("/").split("/")[-1]), route=route,
                phase=phase, band=band, distance_m=round(distance), name=r.get("species"),
                date=r["eventDate"][:10], error_m=r["coordinateUncertaintyInMeters"]))
    result = dict(route=route, phase=phase, bbox_records=len(rows), candidates=candidates)
    path.write_bytes(gzip.compress(json.dumps(result).encode()))
    return result


def get_details(ids, cache):
    for i in range(0,len(ids),25):
        batch = ids[i:i+25]
        missing = [k for k in batch if not (cache/f"obs_{k}.json.gz").exists()]
        if missing:
            result = get(INAT + "/" + ",".join(map(str, missing)), {})
            assert set(missing) == {r["id"] for r in result["results"]}
            for r in result["results"]:
                value = {k:r.get(k) for k in ("id","description","tags","ofvs","annotations","photos","comments","location","positional_accuracy")}
                (cache/f"obs_{r['id']}.json.gz").write_bytes(gzip.compress(json.dumps(value).encode()))
            time.sleep(1.1)


def larva_window(record):
    stamp = date.fromisoformat(record["date"])
    start, end = (stamp+timedelta(days=n) for n in (-14,14))
    ident = int(record["source"].split("/")[-1])
    larva = get(INAT+"/"+str(ident), {})["results"][0]
    lat, lon = map(float, larva["location"].split(","))
    # Bounding rectangle encloses the 1-km search circle at all six study routes.
    p = dict(decimalLatitude=f"{lat-.013},{lat+.013}", decimalLongitude=f"{lon-.02},{lon+.02}",
             eventDate=f"{start},{end}", datasetKey=EBIRD)
    ebird = pages(p)
    inat = get(INAT, dict(taxon_id=3,quality_grade="research",lat=lat,lng=lon,radius=1.2,
                         d1=str(start), d2=str(end), per_page=0))
    # Counts refer to enclosing windows; a nonempty return requires an individual distance check.
    return dict(larva_id=ident, start=str(start), end=str(end), inat_within_1200m=inat["total_results"],
                ebird_enclosing_bbox=len(ebird))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cache",type=Path)
    args = ap.parse_args()
    jobs = [(args.cache,r,p,ys) for r in REGIONS for p,ys in zip(PHASES, YEARS[r[:2]])]
    with ThreadPoolExecutor(4) as ex:
        frame = list(ex.map(get_corridor, jobs))
    ids = sorted(r["id"] for z in frame for r in z["candidates"])
    assert len(set(ids)) == len(ids)
    local = json.loads((HERE/"host_larva_results.json").read_bytes())["local"]
    larvae = [r for r in local if r["group"] == "larvae"]
    all_larvae = [(job[0],job[1],row) for job in source_jobs() if job[-1] == "larvae"
                  for row in json.loads(gzip.decompress(path_for(args.cache,job).read_bytes()))["rows"]]
    obs_ids = set(ids) | {int(r["source"].split("/")[-1]) for _,_,r in all_larvae}
    get_details(sorted(obs_ids), args.cache)
    windows = [larva_window(r) for r in larvae]
    summaries = []
    photo_ids = set()
    for cell in frame:
        records = cell["candidates"]
        pictures = [json.loads(gzip.decompress((args.cache/f"obs_{r['id']}.json.gz").read_bytes()))["photos"] for r in records]
        photo_ids.update(photo["id"] for photos in pictures for photo in photos)
        summaries.append(dict(route=cell["route"], phase=cell["phase"], bbox_records=cell["bbox_records"],
            bands=dict(Counter(r["band"] for r in records)), with_photo=sum(map(bool,pictures)),
            photo_entries=sum(map(len,pictures))))
    # Named host fields have a different evidential meaning from an explicit feeding report.
    links = []
    source_text = {167962694: "Jacobaea vulgaris", 120838082: "Polygonum sp. (observer spelling uncertain)",
                   124785568: "Pancratium maritimum"}
    for route, phase, row in all_larvae:
        ident = int(row["source"].split("/")[-1])
        detail = json.loads(gzip.decompress((args.cache/f"obs_{ident}.json.gz").read_bytes()))
        def link(evidence, plant, partner=None):
            links.append(dict(source=row["source"], route=route, phase=phase, date=row["date"],
                larva=row["name"], reported_plant=plant, evidence=evidence, partner=partner,
                distance_km=round(AXES[route].band(row)[1]/1000,2)))
        for v in detail["ofvs"]:
            name = (v.get("taxon") or {}).get("name") or v.get("value")
            if name and v["name"] in {"Feeding on","Eating","Host","Host plant","Host Plant ID","Name of Host Plant"}:
                link(v["name"], name)
        if ident in source_text:
            assert "feeding on" in detail["description"].lower()
            link("observer described feeding", source_text[ident])
        if ident == 207652457:
            partner_id = 207652456
            partner = get(INAT + "/" + str(partner_id), {})["results"][0]
            assert any(str(partner_id) in str(v["value"]) for v in detail["ofvs"])
            assert any(str(ident) in str(v["value"]) for v in partner["ofvs"])
            assert "feeding on" in partner["description"].lower()
            link("reciprocal feeding record", partner["taxon"]["name"], f"https://www.inaturalist.org/observations/{partner_id}")
    out = dict(frame=summaries, distinct_bird_photos=len(photo_ids), larva_windows=windows,
               larval_metadata_inspected=len(all_larvae), selected_plant_links=links)
    (HERE/"corridor_bird_screen.json").write_text(json.dumps(out,indent=2)+"\n",encoding="utf8")
