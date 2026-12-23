"""Compare tagged vultures on a dated rail trail and a nearby reach with documented freight movements."""

import json
from pathlib import Path
import argparse

import pandas as pd
import shapely as sh
from shapely.ops import transform, substring

import analyze_belgian_rail_flights as be
import analyze_savannah_vulture_rail as us
from compare_hwi_rail_flights import COLS, METRICS


def references(line, excluded):
    axes = {"rail": [line]}
    for side, offset in [("left", 500), ("right", -500)]:
        pieces = line.offset_curve(offset).difference(excluded)
        axes[side] = be.parts(pieces)
    return axes


def run(work):
    frozen = json.loads((be.DOCS / "low_hwi_savannah_results.json").read_bytes())
    assert us.checksum(work / us.GPS, "md5") == frozen["gps_md5"]
    assert all(
        us.checksum(work / (c + ".zip"), "sha256") == v
        for c, v in frozen["tiger2015_sha256"].items()
    )
    reports = json.loads((be.DOCS / "augusta_train_reports.json").read_bytes())
    way = json.loads((be.DOCS / "north_augusta_former_way.json").read_bytes())
    former = transform(
        us.GPS_PROJECT.transform, sh.LineString([n[2:] for n in way["nodes"]])
    )
    reaches, _ = us.railway_reaches(work)
    lines = [sh.union_all(r["rail"]) for r in reaches]
    candidates = []
    for r in reports["records"]:
        if len(r["locations"]) != 1:
            continue
        lon, lat = map(float, r["locations"][0])
        pt = sh.Point(us.GPS_PROJECT.transform(lon, lat))
        hits = [i for i, line in enumerate(lines) if pt.distance(line) <= 25]
        if len(hits) == 1:
            candidates.append(
                (
                    pt.distance(former),
                    hits[0],
                    r["gradecrossingid"],
                    r["date"][:10],
                    pt.distance(lines[hits[0]]),
                )
            )
    distance, i, crossing, _, snap = min(candidates)
    active = lines[i]
    assert active.geom_type == "LineString" and active.length <= former.length
    mid = former.length / 2
    old = substring(former, mid - active.length / 2, mid + active.length / 2)
    excluded = sh.union_all([former, *lines]).buffer(250)
    routes = {
        "active": references(active, excluded),
        "former": references(old, excluded),
    }
    axes = {r + "_" + s: parts for r, a in routes.items() for s, parts in a.items()}
    result = dict(
        former_full_m=former.length,
        axis_metres={k: sum(v.length for v in g) for k, g in axes.items()},
        train_reports=len(reports["records"]),
        candidate_crossings=len({r[2] for r in candidates}),
        crossing_id=crossing,
        train_dates=[r[3] for r in candidates if r[2] == crossing],
        distance_from_former_m=distance,
        distance_from_active_m=snap,
        species={},
    )
    source = pd.read_csv(work / us.GPS, usecols=COLS, low_memory=False)
    for species in us.SPECIES:
        steps, _ = us.movement_steps(
            source[source["individual-taxon-canonical-name"].eq(species)].copy()
        )
        all_bouts = be.bouts(steps, [former])
        b = pd.concat(
            [be.bouts(steps, g).assign(axis=k) for k, g in axes.items() if g],
            ignore_index=True,
        )
        summary = {
            "former_full_bouts": len(all_bouts),
            "former_full_birds": int(all_bouts.bird.nunique()),
            "axes": {},
        }
        for k in axes:
            z = b[b.axis.eq(k)]
            summary["axes"][k] = dict(
                bouts=len(z),
                birds=int(z.bird.nunique()),
                assessable_crossing=int(z.crossing.notna().sum()),
                crossing_bouts=int(z.crossing.sum()),
            )
        for m in METRICS:
            v = (
                b.groupby(["bird", "quarter", "axis"])[m]
                .mean()
                .unstack("axis")
                .reindex(columns=list(axes))
            )

            def excess(v, r):
                return v[r + "_rail"] - (v[r + "_left"] + v[r + "_right"]) / 2

            both = v[["active_rail", "former_rail"]].dropna()
            summary[m] = dict(
                birds_with_both_real=int(both.index.unique("bird").size),
                bird_quarters_both_real=len(both),
                paired=be.matched(
                    v, lambda f: excess(f, "active") - excess(f, "former"), list(axes)
                ),
            )
            for r in routes:
                rr = [r + "_" + s for s in us.SIDES]
                summary[m][r] = be.matched(v, lambda f: excess(f, r), rr)
        result["species"][species] = summary
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work", type=Path)
    args = p.parse_args()
    (be.DOCS / "north_augusta_flights.json").write_text(
        json.dumps(run(args.work), indent=2, allow_nan=False) + "\n", encoding="utf8"
    )
