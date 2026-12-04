"""Collect coarse GBIF butterfly species counts and join the measured crossings."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import gzip
import hashlib
import json
import math
from pathlib import Path
import time
from zipfile import ZipFile

import numpy as np
from pyproj import Transformer
import requests
from scipy.special import gammaln

from analyze_plant_bird_bridge import DOCS, edge_key

DATASET = "50c9509d-22c7-4a22-a47d-8c48425ef4a7"
FAMILIES = dict(Papilionidae=9417, Hesperiidae=6953, Hedylidae=6951, Pieridae=5481,
                Nymphalidae=7017, Lycaenidae=5473, Riodinidae=1933999)
CROSS_SHA = "91e0cc684b16f6cfa23a8fc31ea1ef5845fed44e748fc06c84e316e740849c18"
BASE = "https://api.gbif.org/v1"
GRID = Transformer.from_crs(6933, 4326, always_xy=True)


def get(url, params):
    for attempt in range(6):
        try:
            response = requests.get(url, params=params, timeout=(12, 70),
                                    headers={"User-Agent": "tetsu-railway-ecology/1.0"})
            response.raise_for_status()
            return response.json()
        except requests.RequestException as exc:
            if attempt == 5 or (exc.response is not None and
                                400 <= exc.response.status_code < 500 and exc.response.status_code != 429):
                raise
            time.sleep(min(30, 2**attempt))


def query(cell, year):
    x = -17_400_000 + cell[0] * 200_000
    y = -7_400_000 + cell[1] * 200_000
    west, south = GRID.transform(x, y)
    east, north = GRID.transform(x + 200_000, y + 200_000)
    assert -180 <= west < east <= 180 and -90 <= south < north <= 90
    return dict(datasetKey=DATASET, taxonKey=list(FAMILIES.values()), year=year,
                decimalLongitude=f"{west:.11f},{east - 1e-10:.11f}",
                decimalLatitude=f"{south:.11f},{north - 1e-10:.11f}",
                coordinateUncertaintyInMeters="0,1000", hasGeospatialIssue="false",
                occurrenceStatus="PRESENT", basisOfRecord="HUMAN_OBSERVATION",
                limit=0, facet="speciesKey", facetLimit=1000)


def fetch(job):
    folder, cell, year = job
    path = folder / f"{cell[0]}_{cell[1]}_{year}.json"
    params = query(cell, year)
    if path.exists():
        cached = json.loads(path.read_bytes())
        if cached["query"] != params:
            raise ValueError("Cached species counts use a different query")
        return cached
    counts = {}
    offset = 0
    while True:
        data = get(BASE + "/occurrence/search", {**params, "facetOffset": offset})
        facets = data["facets"]
        assert len(facets) == 1 and facets[0]["field"] == "SPECIES_KEY"
        batch = facets[0]["counts"]
        if not batch:
            break
        for entry in batch:
            key = entry["name"]
            assert key not in counts and entry["count"] > 0
            counts[key] = entry["count"]
        offset += len(batch)
        # Confirm completion even on servers that return fewer than facetLimit.
        if sum(counts.values()) == data["count"]:
            break
    assert sum(counts.values()) <= data["count"]
    row = dict(cell=list(cell), year=year, query=params, total=data["count"],
               retrieved_utc=datetime.now(timezone.utc).isoformat(), counts=counts)
    temp = path.with_suffix(".tmp")
    temp.write_text(json.dumps(row, sort_keys=True), encoding="utf8")
    temp.replace(path)
    return row


def detection(row):
    counts = row["counts"]
    n = sum(counts.values())
    if n < 50 or len(counts) < 20:
        return None
    ids = sorted(counts)
    abundance = np.array([counts[k] for k in ids])
    # P(no detection) in a draw of 50 records without replacement.
    m = n - abundance
    miss = np.zeros(len(ids))
    ok = m >= 50
    miss[ok] = np.exp(gammaln(m[ok]+1)-gammaln(m[ok]-49)
                      - gammaln(n+1)+gammaln(n-49))
    return dict(zip(ids, np.clip(1-miss, 0, 1)))


def butterfly(pair, cell_data, probabilities):
    a, b = pair
    pp, qq = probabilities[a], probabilities[b]
    if pp is None or qq is None:
        return None
    shared = sum(pp[k]*qq[k] for k in sorted(pp.keys() & qq.keys()))
    union = sum(pp.values())+sum(qq.values())-shared
    result = dict(similarity=shared/union)
    for field, measure in (("records", lambda d: sum(d.values())), ("species", len)):
        x, y = [math.log1p(measure(cell_data[k]["counts"])) for k in pair]
        result["butterfly_"+field+"_mean"] = (x+y)/2
        result["butterfly_"+field+"_gap"] = abs(x-y)
    return result


def habitat(row):
    result = {}
    for name, segment in row["status"].items():
        if not segment["complete_raster"]:
            return None
        m = segment["measurement"]
        if m is None:
            assert segment["n_crossing"] == 0
            forest = natural = dependent = 0.
        else:
            forest = m["all_open"]["forest_flank"]
            natural = m["natural_open"]["any_edge"]
            dependent = m["all_open"]["any_edge"] - natural
        result.update({name+"_forest": forest, name+"_natural": natural,
                       name+"_dependent": dependent})
    return result


def main(work):
    cache = work / "gbif_butterfly_cells"
    cache.mkdir(exist_ok=True, parents=True)
    bridge_path = DOCS / "plant_bird_bridge_inputs.json.gz"
    rows = json.loads(gzip.decompress(bridge_path.read_bytes()))["rows"]
    crossing_path = work / "crossing.zip"
    if hashlib.sha256(crossing_path.read_bytes()).hexdigest() != CROSS_SHA:
        raise ValueError("Crossing measurement archive changed")
    with ZipFile(crossing_path) as z:
        source = json.loads(z.read("hwi_point_scoped_crossing_edge.json"))["rows"]
    cross = {(tuple(r["a"]), tuple(r["b"])): habitat(r) for r in source}
    assert len(cross) == len(source) == 537
    for family, key in FAMILIES.items():
        taxon = get(f"{BASE}/species/{key}", {})
        assert taxon["canonicalName"] == family and taxon["rank"] == "FAMILY" and taxon["order"] == "Lepidoptera"
    cells = sorted({c for r in rows for c in edge_key(r)})
    assert len(cells) == 186
    jobs = [(cache, c, y) for y in (2023, 2024, 2025) for c in cells]
    with ThreadPoolExecutor(max_workers=5) as pool:
        cells_data = list(pool.map(fetch, jobs))
    by_key = {(r["year"],tuple(r["cell"])): r for r in cells_data}
    probabilities = {k: detection(v) for k,v in by_key.items()}
    joined = []
    for r in rows:
        edge = edge_key(r)
        pair = [(r["year"],k) for k in edge]
        joined.append(dict(year=r["year"], edge=r["edge"], habitat=cross[edge],
                           butterfly=butterfly(pair, by_key, probabilities)))
    receipts = [dict(cell=r["cell"],year=r["year"],total=r["total"],identified=sum(r["counts"].values()),
                     species=len(r["counts"]),retrieved_utc=r["retrieved_utc"],
                     counts_sha256=hashlib.sha256(json.dumps(r["counts"],sort_keys=True).encode()).hexdigest())
                for r in cells_data]
    out = dict(dataset=DATASET, families=FAMILIES, example_query=cells_data[0]["query"],
               bridge_sha256=hashlib.sha256(bridge_path.read_bytes()).hexdigest(),
               crossing_sha256=CROSS_SHA, cells=receipts, rows=joined)
    target = DOCS / "plant_bird_butterfly_inputs.json.gz"
    with target.open("wb") as f:
        with gzip.GzipFile(fileobj=f, mode="wb", mtime=0) as z:
            z.write(json.dumps(out, separators=(",", ":"), allow_nan=False).encode())


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("work", type=Path, help="Directory containing GitHub artifact 15480268908 as crossing.zip")
    main(ap.parse_args().work)
