"""Audit the observed angle at the crossing itself, beyond the local axes at the survey endpoints."""

import sys
import json
import numpy as np
from pyproj import Transformer
from shapely.geometry import LineString, Point
from shapely.ops import transform
from hwi_directional_geometry import nearest, tangent
from forest_edge_rail_pairs import network_frames
from hwi_edge_band_sources import WORK, SOURCE
from analyze_hwi_edge_distance_bands import load


def angle(seg, edge):
    q = seg.intersection(edge)
    if q.geom_type != "Point" or q.is_empty:
        return None
    v = np.diff(np.array(seg.coords), axis=0)[0]
    t = tangent(edge, edge.project(q))
    if not np.isfinite(t).all():
        return None
    return float(np.degrees(np.arccos(np.clip(abs(v @ t) / np.linalg.norm(v), 0, 1))))


def run(region):
    forest = load(WORK / (region + "_forest.json"))
    rail = load(WORK / (region + "_rail_pairs.json"))["rows"]
    rows = []
    proj = {}
    for r in forest:
        if r["direction"] != "across":
            continue
        lon, lat = r["xy"][0]
        epsg = (32600 if lat > 0 else 32700) + int((lon + 180) // 6) + 1
        if epsg not in proj:
            proj[epsg] = Transformer.from_crs(4326, epsg, always_xy=True)
        t = proj[epsg]
        edge = transform(t.transform, LineString(r["edge_lonlat"]))
        seg = transform(t.transform, LineString(r["xy"]))
        rows.append(
            dict(status=r["status"], events=r["events"], degrees=angle(seg, edge))
        )
    for cell, sites, epsg, a, _, _ in network_frames(WORK, SOURCE, region):
        v = {r.eventID: (r.x, r.y) for r in sites.itertuples()}
        for r in rail:
            if r["direction"] != "across" or tuple(r["cell"]) != cell:
                continue
            xy = [v[h] for h in r["events"]]
            line = nearest(Point(xy[0]), a)
            assert line is not None and a[1][line][0] == r["route"]
            rows.append(
                dict(
                    status=r["status"],
                    events=r["events"],
                    degrees=angle(LineString(xy), a[0][line]),
                )
            )
    (WORK / (region + "_angles.json")).write_text(json.dumps(rows), encoding="utf8")


if __name__ == "__main__":
    for k in sys.argv[1:]:
        run(k)
