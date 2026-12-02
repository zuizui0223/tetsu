"""Locate low-HWI checklist detections at Belgian railway survey locations."""

import argparse
import json
from pathlib import Path

import analyze_belgian_rail_flights as be
import pandas as pd
from analyze_oostende_interruption import route_axes, windows
from screen_interruption_tracking_records import query
from shapely.geometry import Point
from shapely.ops import unary_union


def main(gps, cache, avonet):
    traits = (
        pd.read_csv(avonet, encoding="latin1")
        .set_index("Species1")["Hand-Wing.Index"]
        .dropna()
    )
    lines = {
        k: unary_union(v) for k, v in route_axes(gps).items() if k in ("50A", "66")
    }
    cached = json.loads((be.DOCS / "interruption_tracking_coverage.json").read_bytes())
    hits = []
    fetched = {}
    for period in windows():
        params = dict(cached["events"]["Oostende_and_comparators"][period]["query"])
        params.pop("basisOfRecord")
        params["datasetKey"] = "4fa7b334-ce0d-4e88-aaae-2e0c138d049e"
        rows = []
        while True:
            page = query(dict(params, offset=len(rows)), cache)
            rows.extend(page["results"])
            if page["endOfRecords"]:
                break
        if not len({r["key"] for r in rows}) == len(rows) == page["count"]:
            raise ValueError("Incomplete eBird window")
        fetched[period] = len(rows)
        for r in rows:
            if r.get("occurrenceStatus") not in ("DETECTED", "PRESENT") or not all(
                r.get(k) for k in ("eventID", "recordedBy", "species", "locality")
            ):
                continue
            point = Point(
                *be.CRS.transform(r["decimalLongitude"], r["decimalLatitude"])
            )
            d, route = min((g.distance(point), k) for k, g in lines.items())
            if d <= 1000:
                hits.append(
                    (
                        period,
                        route,
                        r["eventID"],
                        r["recordedBy"],
                        r["locality"],
                        r["species"],
                    )
                )
    df = pd.DataFrame(
        hits, columns=["period", "route", "list", "observer", "site", "species"]
    ).drop_duplicates()
    out = {}
    for route in lines:
        block = df[df.route.eq(route)]
        history = block.groupby(["observer", "site"]).period.nunique()
        common = set(history[history.eq(3)].index)
        repeated = (
            block[[pair in common for pair in zip(block.observer, block.site)]]
            if not block.empty
            else block
        )
        groups = {}
        for period in windows():
            visits = block[block.period.eq(period)]
            same = repeated[repeated.period.eq(period)]
            species = set(visits.species)
            groups[period] = {
                "checklists": visits["list"].nunique(),
                "sites": visits.site.nunique(),
                "observers": visits.observer.nunique(),
                "all_species": len(species),
                "unknown_HWI": sorted(sp for sp in species if sp not in traits),
                "low_HWI": sorted(
                    sp for sp in species if sp in traits and traits[sp] < 21
                ),
                "matched_checklists": same["list"].nunique(),
            }
        names = set()
        for _, obs in repeated.groupby(["observer", "site"]):
            for sp, n in obs.groupby("species").period.nunique().items():
                if n == 3 and sp in traits and traits[sp] < 21:
                    names.add(sp)
        out[route] = {
            "windows": groups,
            "same_observer_site_all_windows": len(common),
            "low_HWI_at_same_observer_site_all_windows": {
                sp: float(traits[sp]) for sp in sorted(names)
            },
        }
    (be.DOCS / "oostende_checklist_species.json").write_text(
        json.dumps({"rectangle_records": fetched, "routes": out}, indent=2),
        encoding="utf8",
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ("gps", "cache", "avonet"):
        p.add_argument(arg, type=Path)
    a = p.parse_args()
    main(a.gps, a.cache, a.avonet)
