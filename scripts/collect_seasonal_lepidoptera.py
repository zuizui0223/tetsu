"""Collect monthly, stage-labelled Lepidoptera occurrences for fixed railway cells."""
import argparse
import json
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from zipfile import ZipFile
from build_plant_bird_butterfly import BASE, get, query


def collect(job):
    cell, stage, directory = job
    path = directory / f"{cell[0]}_{cell[1]}_{stage}.json"
    params = dict(query(cell, "2023,2025"), taxonKey=797, facet="month", facetLimit=12)
    if stage == "larvae":
        params["lifeStage"] = "Larva"
    if path.exists() and json.loads(path.read_bytes())["query"] == params:
        return
    data = get(BASE + "/occurrence/search", params)
    counts = {v["name"]: v["count"] for v in data["facets"][0]["counts"]}
    assert sum(counts.values()) <= data["count"]
    path.write_text(json.dumps(dict(query=params, months=counts, total=data["count"],
                                    retrieved_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("frame", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    with ZipFile(args.frame) as archive:
        rows = json.loads(archive.read(archive.namelist()[0]))["years"]["2023"]
    cells = sorted({tuple(r[k]) for r in rows for k in ("a", "b")})
    with ThreadPoolExecutor(6) as pool:
        for i, _ in enumerate(pool.map(collect, ((c, s, args.out) for c in cells for s in ("all", "larvae")))):
            if i % 100 == 0:
                print(i, 2 * len(cells), flush=True)
