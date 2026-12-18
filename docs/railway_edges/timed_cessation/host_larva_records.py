"""Fetch spring–summer occurrence records for the fixed rail-event comparison."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import gzip
import hashlib
import json
from pathlib import Path
import sys

from observations import REGIONS, YEARS

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "scripts"))
from build_plant_bird_butterfly import BASE, FAMILIES, get, query

HOSTS = {3042845: "Brassica oleracea", 5708780: "Barbarea vulgaris"}
TITS = {"ES": [9705453], "JP": [5844847, 6101070], "SK": [5844847, 6101070]}
PIERIS = 1920496
PHASES = ("before", "early", "late")


def jobs():
    for group in ("larvae", "birds", "hosts", "adults"):
        for route, cells in REGIONS.items():
            for phase, years in zip(PHASES, YEARS[route[:2]]):
                for cell in cells:
                    yield route, phase, years, cell, group


def path_for(cache, job):
    route, phase, _, cell, group = job
    suffix = "_both_names" if group == "birds" and route[:2] != "ES" else ""
    return cache / f"{route}_{phase}_{cell[0]}_{cell[1]}_{group}{suffix}.json.gz"


def fetch(cache, job):
    route, phase, years, cell, group = job
    path = path_for(cache, job)
    p = query(cell, ",".join(map(str, years)))
    del p["facet"], p["facetLimit"]
    p.update(month="4,7", limit=100, taxonKey=797)
    if group in ("larvae", "adults"):
        p["lifeStage"] = "Larva" if group == "larvae" else "Adult"
    elif group == "hosts":
        p["taxonKey"] = list(HOSTS)
    else:
        keys = TITS[route[:2]]
        p["taxonKey"] = keys if len(keys) > 1 else keys[0]
    if group == "adults":
        p["limit"] = 0
    if path.exists():
        assert json.loads(gzip.decompress(path.read_bytes()))["query"] == p
        return
    offset = 0
    rows = {}
    while True:
        page = get(BASE + "/occurrence/search", dict(p, offset=offset))
        if offset == 0:
            expected = page["count"]
        assert expected == page["count"]
        if group == "adults":
            break
        for r in page["results"]:
            assert r["datasetKey"] == p["datasetKey"] and r["year"] in years and 4 <= r["month"] <= 7
            assert 0 <= r["coordinateUncertaintyInMeters"] <= 1000
            assert r["key"] not in rows
            if group == "larvae":
                assert r["lifeStage"] == "Larva"
            if group == "hosts":
                assert r["speciesKey"] in HOSTS
            if group == "birds":
                assert r["speciesKey"] in TITS[route[:2]]
            uid = r.get("recordedByIDs") or r.get("recordedBy")
            observer = hashlib.sha256(str(uid).encode()).hexdigest()[:16] if uid else None
            rows[r["key"]] = dict(key=r["key"], source=r["references"], family=r.get("familyKey"),
                species=r.get("speciesKey"), name=r.get("species"), date=r["eventDate"][:10],
                observer=observer, lon=r["decimalLongitude"], lat=r["decimalLatitude"],
                error=r["coordinateUncertaintyInMeters"])
        offset += len(page["results"])
        if page["endOfRecords"]:
            break
        assert page["results"]
    if group != "adults":
        assert len(rows) == expected
    obj = dict(query=p, retrieved=datetime.now(timezone.utc).isoformat(), count=expected, rows=list(rows.values()))
    tmp = path.with_suffix(".tmp")
    tmp.write_bytes(gzip.compress(json.dumps(obj, ensure_ascii=False).encode("utf8")))
    tmp.replace(path)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cache", type=Path)
    args = ap.parse_args()
    args.cache.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(4) as ex:
        list(ex.map(lambda j: fetch(args.cache, j), jobs()))
