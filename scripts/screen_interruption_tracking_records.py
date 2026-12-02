"""Audit instrument records near each actual service interruption and classify wing shape."""

import argparse
import hashlib
import json
import math
import sys
from collections import Counter
from datetime import date, datetime, timedelta, timezone
from pathlib import Path

import analyze_belgian_rail_flights as be
import pandas as pd
import requests
from analyze_oostende_interruption import route_axes, windows
from pyproj import Transformer
from shapely.geometry import Point
from shapely.ops import transform, unary_union

sys.path.insert(0, str(be.DOCS / "timed_cessation"))
from cover import geometries

API = "https://api.gbif.org/v1/occurrence/search"


def query(params, cache):
    name = hashlib.sha256(json.dumps(params, sort_keys=True).encode()).hexdigest()[:20]
    path = cache / (name + ".json")
    if not path.exists():
        r = requests.get(API, params=params, timeout=80)
        r.raise_for_status()
        path.write_bytes(r.content)
    return json.loads(path.read_bytes())


def screen(geo, crs, periods, cache, hwi):
    to_wgs = Transformer.from_crs(crs, 4326, always_xy=True)
    to_local = Transformer.from_crs(4326, crs, always_xy=True)
    box = transform(to_wgs.transform, geo.buffer(5000)).bounds
    minx, miny = [math.floor(v * 10000) / 10000 for v in box[:2]]
    maxx, maxy = [math.ceil(v * 10000) / 10000 for v in box[2:]]
    result = {}
    for period, (start, end) in periods.items():
        params = {
            "basisOfRecord": "MACHINE_OBSERVATION",
            "taxonKey": 212,
            "hasCoordinate": "true",
            "decimalLongitude": f"{minx},{maxx}",
            "decimalLatitude": f"{miny},{maxy}",
            "eventDate": f"{start},{end}",
            "limit": 300,
        }
        rows = []
        while True:
            page = query(dict(params, offset=len(rows)), cache)
            rows.extend(page["results"])
            if page["endOfRecords"]:
                break
        if len(rows) != page["count"] or len({r["key"] for r in rows}) != len(rows):
            raise ValueError("Incomplete GBIF window")
        by_distance = {}
        for radius in [250, 5000]:
            hits = [
                r
                for r in rows
                if Point(
                    *to_local.transform(r["decimalLongitude"], r["decimalLatitude"])
                ).distance(geo)
                <= radius
            ]
            counts = Counter(
                r.get("species", r.get("scientificName", "unknown")) for r in hits
            )
            by_distance[str(radius)] = {
                "records": len(hits),
                "species": {
                    sp: {"records": n, "HWI": hwi.get(sp)}
                    for sp, n in sorted(counts.items())
                },
                "low_HWI_records": sum(
                    n for sp, n in counts.items() if sp in hwi and hwi[sp] < 21
                ),
                "unmatched_records": sum(
                    n for sp, n in counts.items() if sp not in hwi
                ),
                "datasets": dict(Counter(r["datasetKey"] for r in hits)),
            }
        result[period] = {
            "query": params,
            "rectangle_count": len(rows),
            "within_metres": by_distance,
        }
    return result


def main(work, gps, avonet, cache):
    cache.mkdir(parents=True, exist_ok=True)
    traits = pd.read_csv(avonet, encoding="latin1").dropna(subset=["Hand-Wing.Index"])
    if traits.Species1.duplicated().any():
        raise ValueError("Nonunique AVONET species keys")
    hwi = dict(zip(traits.Species1, traits["Hand-Wing.Index"]))
    result = {}
    axes = route_axes(gps)
    dates = {p: (ds[0].date(), ds[-1].date()) for p, ds in windows().items()}
    result["Oostende_and_comparators"] = screen(
        unary_union([line for parts in axes.values() for line in parts]),
        32631,
        dates,
        cache,
        hwi,
    )
    source = geometries(work)
    for key, day in [
        ("ES_stop", date(2021, 1, 8)),
        ("SK_stop", date(2018, 4, 1)),
        ("JP_stop", date(2019, 4, 1)),
    ]:
        line = source[key]
        crs = 32600 + int((line.centroid.x + 180) // 6) + 1
        local = transform(
            Transformer.from_crs(4326, crs, always_xy=True).transform, line
        )
        dates = {
            "before": (day.replace(year=day.year - 1), day - timedelta(days=1)),
            "after": (day, day.replace(year=day.year + 1) - timedelta(days=1)),
        }
        result[key] = screen(local, crs, dates, cache, hwi)
    out = {
        "prepared_utc": datetime.now(timezone.utc).date().isoformat(),
        "avonet_sha256": hashlib.sha256(avonet.read_bytes()).hexdigest(),
        "events": result,
    }
    (be.DOCS / "interruption_tracking_coverage.json").write_text(
        json.dumps(out, indent=2, allow_nan=False), encoding="utf8"
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ("work", "gps", "avonet", "cache"):
        p.add_argument(arg, type=Path)
    a = p.parse_args()
    main(a.work, a.gps, a.avonet, a.cache)
