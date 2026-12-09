"""Search for individual surveyed points by wooded former lines before requiring a directional pair."""

from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import sys, json
import numpy as np
from pyproj import Transformer
from shapely import STRtree, points
from shapely.geometry import Point
from hwi_directional_geometry import nearest, agrees
from bird_first_direction import consistent
from analyze_hwi_directional_sites import transects, cover_class
from forest_edge_rail_pairs import network_frames, query
from hwi_edge_band_sources import SOURCE, WORK, OLD
from analyze_hwi_edge_distance_bands import band


def examine(region):
    records = []
    req = set()
    terms = Counter()
    for cell, sites, epsg, a, b, french in network_frames(WORK, SOURCE, region):
        old = STRtree([line for line, tag in zip(a[0], a[1]) if tag[1] == "former"])
        near = np.unique(
            old.query(points(sites.x, sites.y), predicate="dwithin", distance=1000)[0]
        )
        terms["visits_within_1km_of_mapped_former"] += len(near)
        inv = Transformer.from_crs(epsg, 4326, always_xy=True)
        cache = {}
        for r in sites.iloc[near].itertuples():
            key = (r.lon, r.lat)
            if key not in cache:
                p = Point(r.x, r.y)
                k = nearest(p, a)
                cache[key] = None
                if k is None or a[1][k][1] != "former" or a[1][k][0] == "890605":
                    continue
                line = a[0][k]
                foot = line.project(p)
                off = line.distance(p)
                if not 15 <= off <= 1000 or not 50 < foot < line.length - 50:
                    continue
                cuts = transects(dict(lo=foot, hi=foot), line)
                if not cuts:
                    continue
                if french:
                    if not all(agrees(Point(v[0]), a[1][k], b) for v in cuts):
                        continue
                elif not consistent(cuts, "former", a, b):
                    continue
                geo = [
                    [tuple(round(w, 7) for w in inv.transform(*xy)) for xy in cut]
                    for cut in cuts
                ]
                from hwi_directional_sources import GRID

                if any(
                    tuple(
                        int((v + c) // 200000)
                        for v, c in zip(GRID.transform(*z[0]), (17400000, 7400000))
                    )
                    != cell
                    for z in geo
                ):
                    continue
                cache[key] = a[1][k][0], off, geo
            if not cache[key]:
                continue
            route, off, geo = cache[key]
            records.append(
                (r.eventID, r.date, int(r.year), route, off, cell, geo, [r.lon, r.lat])
            )
            for cut in geo:
                req.update(
                    (y, *xy) for y in (2017, 2018, r.year - 1, r.year) for xy in cut
                )
    print(region, len(records), len(req), "point land-cover samples", flush=True)
    vals, tags = query(req, OLD, SOURCE, memory_only=True)
    out = []
    for ev, dt, y, route, off, cell, geo, xy in records:
        label, measure = cover_class(geo, vals, y)
        terms[label] += 1
        if label in ("open_former", "closed_former"):
            out.append(
                dict(
                    event=ev,
                    date=dt,
                    year=y,
                    route=route,
                    xy=xy,
                    offset_m=round(off, 2),
                    band=band(off),
                    cell=list(map(int, cell)),
                    foot=geo[2][0],
                    status=label,
                    **measure,
                )
            )
    (WORK / (region + "_wooded_points.json")).write_text(
        json.dumps(
            dict(counts=terms, eligible=out, tiles=tags),
            ensure_ascii=False,
            default=lambda z: z.item(),
        ),
        encoding="utf8",
    )
    print(region, dict(terms), flush=True)


if __name__ == "__main__":
    with ProcessPoolExecutor(2) as pool:
        list(pool.map(examine, sys.argv[1:]))
