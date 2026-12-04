"""Inventory nonrail–rail opportunities per cell, year and endpoint stratum before using bird outcomes."""

import json, sys
from collections import defaultdict
from analyze_hwi_edge_distance_bands import load, pack, balance, distance, ARMS
from hwi_edge_band_sources import WORK


def run(region):
    angles = {
        (tuple(v["events"]), v["status"]): v["degrees"]
        for v in load(WORK / (region + "_angles.json"))
    }
    rows = [
        pack(r)
        for r in load(WORK / (region + "_forest.json"))
        + load(WORK / (region + "_rail_pairs.json"))["rows"]
        if r["status"] in ARMS
        and (
            r["direction"] != "across"
            or (angles[(tuple(r["events"]), r["status"])] or 0) >= 60
        )
    ]
    pool = defaultdict(lambda: defaultdict(list))
    for r in rows:
        pool[(r["key"], r["direction"])][r["status"]].append(r)
    out = []
    for ((cell, y, bins), dr), z in sorted(pool.items()):
        for other in ARMS[1:]:
            opts = []
            for a in z["forest_edge"]:
                for b in z[other]:
                    cal = balance(a, b)
                    if cal is not None:
                        opts.append(
                            (
                                distance(a["center"], b["center"]),
                                cal[0],
                                a["events"],
                                b["events"],
                                a,
                                b,
                            )
                        )
            if not opts:
                continue
            km, _, __, ___, a, b = min(opts, key=lambda t: t[:4])
            out.append(
                dict(
                    cell=cell,
                    year=y,
                    bands=bins,
                    direction=dr,
                    rail_status=other,
                    eligible_pair_combinations=len(opts),
                    nearest_midpoints_km=round(km, 2),
                    forest_events=a["events"],
                    rail_events=b["events"],
                    forest_dates=a["dates"],
                    rail_dates=b["dates"],
                    forest_xy=a["xy"],
                    rail_xy=b["xy"],
                    forest_length_m=a["distance_m"],
                    rail_length_m=b["distance_m"],
                    rail_name=b["route"],
                )
            )
    (WORK / (region + "_band_opportunities.json")).write_text(
        json.dumps(out, ensure_ascii=False), encoding="utf8"
    )


if __name__ == "__main__":
    for k in sys.argv[1:]:
        run(k)
