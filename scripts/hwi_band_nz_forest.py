"""Detect candidate New Zealand edges, then require rail clearance in both national map editions."""

import json
import sys
import pandas as pd
from pyproj import Transformer
from shapely import STRtree
from shapely.geometry import LineString
from shapely.ops import unary_union, transform
from forest_edge_triplets import calculate
from hwi_edge_band_sources import WORK, OLD, SOURCE


def generate():
    f = pd.read_pickle(WORK / "nz_panel.pkl")
    rows = pd.read_pickle(WORK / "nz200101_tracks.pkl")
    calculate(
        WORK,
        SOURCE,
        "nz",
        pair_mode=True,
        survey_frame=f,
        rail_map=([g for _, _, g in rows], 4326),
        shared_tiles=OLD,
    )


def confirm():
    rows = json.loads((WORK / "nz_pairs_candidates.json").read_bytes())["candidates"]
    tracks = [
        g
        for stamp in ("200101", "250101")
        for _, _, g in pd.read_pickle(WORK / ("nz" + stamp + "_tracks.pkl"))
    ]
    idx = STRtree(tracks)
    keep = []
    for r in rows:
        g = unary_union([LineString(r["xy"]), LineString(r["edge_lonlat"])])
        local = idx.query(g.buffer(0.04))
        zone = 32700 + int((r["xy"][0][0] + 180) // 6) + 1
        tr = Transformer.from_crs(4326, zone, always_xy=True)
        if len(local):
            support = transform(tr.transform, g)
            if any(
                support.distance(transform(tr.transform, tracks[i])) <= 1000
                for i in local
            ):
                continue
        keep.append(r)
    (WORK / "nz_forest.json").write_text(json.dumps(keep), encoding="utf8")
    print(len(rows), len(keep), "nonrail pairs surviving both dates", flush=True)


if __name__ == "__main__":
    {"generate": generate, "confirm": confirm}[sys.argv[1]]()
