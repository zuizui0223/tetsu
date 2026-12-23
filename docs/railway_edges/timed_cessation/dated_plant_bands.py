"""Pair dated regional plant records with rail-side distance bands and satellite transects."""

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from pyproj import Transformer
from shapely import MultiPoint, to_wkt
from shapely.geometry.polygon import orient
from shapely.ops import transform
from compare import traits
from cover import VALID, cell
from host_larva_records import BASE, get, query
from host_larva_summary import axes
from observations import HERE, REGIONS, YEARS


def inputs(cache, route, index, polygon, years):
    params = query(REGIONS[route][0], f"{years[0][0]},{years[-1][-1]}")
    for key in ("decimalLatitude", "decimalLongitude", "facet", "facetLimit"):
        del params[key]
    params.update(
        taxonKey=7707728,
        geometry=polygon,
        coordinateUncertaintyInMeters="0,25",
        limit=150,
    )
    key = hashlib.sha256(json.dumps(params, sort_keys=True).encode()).hexdigest()[:18]
    path = cache / f"{route}_{index}_{key}.json.gz"
    if not path.exists():
        seen = set()
        rows = []
        while True:
            page = get(BASE + "/occurrence/search", dict(params, offset=len(rows)))
            if not rows:
                expected = page["count"]
            assert expected == page["count"]
            for r in page["results"]:
                assert r["key"] not in seen
                seen.add(r["key"])
                rows.append(
                    [
                        r["key"],
                        r["decimalLongitude"],
                        r["decimalLatitude"],
                        r["coordinateUncertaintyInMeters"],
                        r["year"],
                        r["month"],
                        r.get("species"),
                        r["eventDate"][:10],
                    ]
                )
            if page["endOfRecords"]:
                break
            assert page["results"]
        assert len(rows) == expected
        temp = path.with_suffix(".tmp")
        temp.write_bytes(gzip.compress(json.dumps(rows).encode()))
        temp.replace(path)
    return json.loads(gzip.decompress(path.read_bytes()))


def site(x, y):
    return math.floor(x / 1000), math.floor(y / 1000)


def run(cache, trait_cache):
    cache.mkdir(exist_ok=True, parents=True)
    trait_cache.mkdir(exist_ok=True, parents=True)
    geometry = axes()
    transects = defaultdict(list)
    for fn in ("transects_100m.json", "transects_100m_sanko.json"):
        for t in json.loads((HERE / fn).read_bytes()):
            transects[t["route"]].append(t)
    heights = traits(trait_cache)["plants"]["scaled_height_nonwoody"]
    out = {}
    for route, axis in geometry.items():
        years = YEARS[route[:2]]
        groups = defaultdict(list)
        for xy in np.asarray(axis.tf.transform(*axis.points.T)).T:
            groups[tuple(np.floor(xy / 15000).astype(int))].append(xy)
        inverse = Transformer.from_crs(axis.tf.target_crs, 4326, always_xy=True)
        polygons = []
        for points in groups.values():
            hull = MultiPoint(points).convex_hull.buffer(625, quad_segs=4)
            polygons.append(
                to_wkt(
                    orient(transform(inverse.transform, hull), sign=1),
                    rounding_precision=6,
                )
            )
        with ThreadPoolExecutor(4) as pool:
            hits = list(
                pool.map(
                    lambda pair: inputs(cache, route, *pair, years), enumerate(polygons)
                )
            )
        rows = {}
        for batch in hits:
            for row in batch:
                assert row[0] not in rows or rows[row[0]] == row
                rows[row[0]] = row
        annual = defaultdict(Counter)
        panels = defaultdict(lambda: defaultdict(set))
        sampled = defaultdict(set)
        covers = defaultdict(list)
        for t in transects[route]:
            xy = axis.tf.transform(*t["points"][0])
            covers[site(*xy)].append(t)
        for _, lon, lat, error, year, month, species, day in rows.values():
            if cell((lon, lat)) not in REGIONS[route] or not species:
                continue
            phase = next((i for i, v in enumerate(years) if year in v), None)
            if phase is None:
                continue
            xy = axis.tf.transform(lon, lat)
            d, nearest = axis.tree.query(xy)
            margin = 50 + error
            band = (
                "near"
                if d + margin <= 120
                else "back"
                if 240 + margin <= d <= 480 - margin
                else None
            )
            if not band:
                continue
            annual[phase][band] += 1
            # Assign both bands to the tile of their nearest axis point.
            tile = site(*axis.tree.data[nearest])
            assert tile in covers
            panels[tile, (month - 1) // 3][phase, band].add(species.lower())
            sampled[phase, band].add(species.lower())
        comparisons = {}
        for post in (1, 2):
            both_near = paired = adequate = with_cover = 0
            for (tile, season), panel in panels.items():
                keys = [(i, b) for i in (0, post) for b in ("near", "back")]
                if all(panel[i, "near"] for i in (0, post)):
                    both_near += 1
                if not all(panel[k] for k in keys):
                    continue
                paired += 1
                if not all(
                    len(panel[k] & heights.keys()) >= 20
                    and len(panel[k] & heights.keys()) / len(panel[k]) >= 0.25
                    for k in keys
                ):
                    continue
                adequate += 1
                if any(
                    all(
                        y in t["years"]
                        and all(c in VALID for c in t["cover"][t["years"].index(y)])
                        for i in (0, post)
                        for y in years[i]
                    )
                    for t in covers[tile]
                ):
                    with_cover += 1
            comparisons[("early", "late")[post - 1]] = dict(
                near_before_after=both_near,
                both_bands_before_after=paired,
                height_eligible=adequate,
                height_and_cover=with_cover,
            )
        source_hash = hashlib.sha256(
            json.dumps(sorted(rows.values()), separators=(",", ":")).encode()
        ).hexdigest()
        out[route] = dict(
            input_sha256=source_hash,
            polygons=len(polygons),
            unique_bbox_records=len(rows),
            periods=[
                dict(
                    years=ys,
                    near_records=annual[i]["near"],
                    background_records=annual[i]["back"],
                    near_height_species=len(sampled[i, "near"] & heights.keys()),
                    background_height_species=len(sampled[i, "back"] & heights.keys()),
                )
                for i, ys in enumerate(years)
            ],
            comparisons=comparisons,
        )
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cache", type=Path)
    ap.add_argument("trait_cache", type=Path)
    args = ap.parse_args()
    (HERE / "dated_plant_bands.json").write_text(
        json.dumps(run(args.cache, args.trait_cache), indent=2) + "\n", encoding="utf8"
    )
