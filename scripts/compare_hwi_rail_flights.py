"""Compare flights on common rail reaches and locate them on the original 200-km boundaries."""

import argparse
import gzip
import json
from pathlib import Path

import numpy as np
import pandas as pd
import shapely as sh
from pyproj import Transformer
from shapely.ops import transform

import analyze_belgian_rail_flights as be
import analyze_savannah_vulture_rail as us

COLS = [
    "timestamp",
    "individual-local-identifier",
    "tag-local-identifier",
    "location-long",
    "location-lat",
    "visible",
    "manually-marked-outlier",
    "sensor-type",
    "individual-taxon-canonical-name",
    "gps:hdop",
    "gps:satellite-count",
]
METRICS = ("alignment", "crossing")


def grid_crossings(lines, native_crs):
    source = json.loads(
        gzip.decompress((be.DOCS / "bbs_landscape_frame.json.gz").read_bytes())
    )
    edges = {tuple(map(tuple, r["edge"])) for r in source["rows"] if r["year"] == 2023}
    assert len(edges) == 537
    network = sh.union_all(lines)
    fwd = Transformer.from_crs(native_crs, 6933, always_xy=True)
    inv = Transformer.from_crs(6933, native_crs, always_xy=True)
    footprint = transform(fwd.transform, network).envelope.buffer(1000)
    found = {}
    for a, b in sorted(edges):
        assert abs(b[0] - a[0]) + abs(b[1] - a[1]) == 1
        x = -17400000 + max(a[0], b[0]) * 200000
        y = -7400000 + max(a[1], b[1]) * 200000
        end = (x, y + 200000) if a[0] != b[0] else (x + 200000, y)
        boundary = sh.LineString([(x, y), end])
        if not footprint.intersects(boundary):
            continue
        axis = transform(inv.transform, sh.segmentize(boundary, 250))
        points = network.intersection(axis)
        if not points.is_empty:
            found[str((a, b))] = (axis, points)
    return found


def boundary_passages(steps, crossings):
    hits = []
    for edge, (axis, points) in crossings.items():
        # Each eligible step is <=1 km. Prefilter only to reduce intersection work.
        x0, y0, x1, y1 = points.bounds
        z = steps[
            steps.x.between(x0 - 1251, x1 + 1251)
            & steps.y.between(y0 - 1251, y1 + 1251)
        ]
        if z.empty:
            continue
        flight = sh.linestrings(np.stack([z[["x", "y"]], z[["u", "v"]]], axis=1))
        keep = sh.crosses(flight, axis)
        cut = sh.intersection(flight[keep], axis)
        local = (
            z.loc[keep, ["bird", "time"]].loc[sh.distance(cut, points) <= 250].copy()
        )
        hits.append(local.assign(edge=edge))
    return (
        pd.concat(hits, ignore_index=True)
        if hits
        else pd.DataFrame(columns=["bird", "time", "edge"])
    )


def passage_summary(frames):
    z = pd.concat(frames, ignore_index=True).drop_duplicates(["bird", "time", "edge"])
    return dict(
        steps=len(z), birds=int(z.bird.nunique()), boundaries=int(z.edge.nunique())
    )


def common_species(bouts, metric):
    strata = {}
    for species, b in bouts.items():
        v = (
            b.groupby(["reach", "quarter", "bird", "side"])[metric]
            .mean()
            .unstack("side")
        )
        v = v.reindex(columns=us.SIDES).dropna()
        v["reference"] = (v.left + v.right) / 2
        strata[species] = v
    left, right = us.SPECIES
    common = (
        strata[left]
        .index.droplevel("bird")
        .unique()
        .intersection(strata[right].index.droplevel("bird").unique())
    )
    assert len(common) > 0
    out = dict(
        reach_quarters=len(common),
        reaches=len(common.unique("reach")),
        year_quarters=len(common.unique("quarter")),
        species={},
    )
    for species, v in strata.items():
        eligible = v[v.index.droplevel("bird").isin(common)]
        means = eligible.groupby(level=["reach", "quarter"])[
            ["rail", "reference"]
        ].mean()
        means = means.reindex(common)
        assert not means.isna().any().any()
        raw = (
            bouts[species]
            .dropna(subset=[metric])
            .set_index(["reach", "quarter", "bird"])
        )
        raw = raw[raw.index.isin(eligible.index)]
        out["species"][species] = dict(
            birds=len(eligible.index.unique("bird")),
            bird_reach_quarters=len(eligible),
            rail=float(means.rail.mean()),
            reference=float(means.reference.mean()),
            difference=float((means.rail - means.reference).mean()),
            bouts_by_side={s: int(raw.side.eq(s).sum()) for s in us.SIDES},
        )
    out["black_minus_turkey_excess"] = (
        out["species"][left]["difference"] - out["species"][right]["difference"]
    )
    return out


def usa(work):
    prior = json.loads((be.DOCS / "low_hwi_savannah_results.json").read_bytes())
    assert us.checksum(work / us.GPS, "md5") == prior["gps_md5"]
    for county, digest in prior["tiger2015_sha256"].items():
        assert us.checksum(work / (county + ".zip"), "sha256") == digest
    reaches, _ = us.railway_reaches(work)
    crossings = grid_crossings([part for r in reaches for part in r["rail"]], 32617)
    source = pd.read_csv(work / us.GPS, usecols=COLS, low_memory=False)
    all_bouts = {}
    passages = {}
    for species in us.SPECIES:
        steps, info = us.movement_steps(
            source[source["individual-taxon-canonical-name"].eq(species)].copy()
        )
        assert info["raw_rows"] == prior["species"][species]["source"]["raw_rows"]
        all_bouts[species] = us.all_bouts(steps, reaches)
        for metric in METRICS:
            original, _ = us.summarize(all_bouts[species], metric)
            assert np.isclose(
                original["difference"], prior["species"][species][metric]["difference"]
            )
        passages[species] = passage_summary([boundary_passages(steps, crossings)])
    results = {m: common_species(all_bouts, m) for m in METRICS}
    assert all(
        results[m]["reach_quarters"] == prior["shared_reach_quarters"][m]
        for m in METRICS
    )
    return dict(
        raw_fixes=len(source),
        grid_boundaries=list(crossings),
        boundary_passages=passages,
        common_reach_quarters=results,
    )


def belgium(work):
    prior = json.loads((be.DOCS / "tracked_gull_movements.json").read_bytes())
    assert (
        us.checksum(be.DOCS / "tracked_gull_axes.json.gz", "sha256")
        == prior["geometry"]["frozen_axes_sha256"]
    )
    axes, _ = be.axes(work)
    routes = ("active", "former")
    crossings = {
        route: grid_crossings(axes[route + "_rail"], 32631) for route in routes
    }
    result = dict(
        grid_boundaries={r: list(v) for r, v in crossings.items()}, species={}
    )
    for species in be.SPECIES:
        bouts = []
        passages = {r: [] for r in routes}
        raw = 0
        for year in be.YEARS:
            name = f"{species}-gps-{year}.csv.gz"
            receipt = prior["gps_archives"][name]
            assert "md5:" + us.checksum(work / name, "md5") == receipt["checksum"]
            steps, n = be.steps(work / name)
            assert n == receipt["rows"]
            raw += n
            for axis, lines in axes.items():
                bouts.append(be.bouts(steps, lines).assign(axis=axis))
            for route in routes:
                passages[route].append(boundary_passages(steps, crossings[route]))
        data = pd.concat(bouts, ignore_index=True)
        result["species"][species] = dict(
            raw_fixes=raw,
            boundary_passages={k: passage_summary(v) for k, v in passages.items()},
        )
        for metric in METRICS:
            v = data.groupby(["bird", "quarter", "axis"])[metric].mean().unstack("axis")
            cols = [r + "_" + s for r in routes for s in us.SIDES]
            common = v.reindex(columns=cols).dropna()
            out = {}
            for r in routes:
                diff = (
                    common[r + "_rail"]
                    - (common[r + "_left"] + common[r + "_right"]) / 2
                )
                bird = diff.groupby(level="bird").mean()
                out[r] = dict(
                    excess=float(bird.mean()), positive_birds=int(bird.gt(0).sum())
                )
            paired = be.results(data)[metric]["active_minus_former"]
            assert np.isclose(
                out["active"]["excess"] - out["former"]["excess"], paired["estimate"]
            )
            assert (
                paired
                == prior["species"][species]["matched"][metric]["active_minus_former"]
            )
            result["species"][species][metric] = dict(paired=paired, by_route=out)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("region", choices=["us", "be"])
    parser.add_argument(
        "work",
        type=Path,
        help="Original GPS and GIS files used for the published comparisons",
    )
    args = parser.parse_args()
    result = usa(args.work) if args.region == "us" else belgium(args.work)
    path = be.DOCS / f"hwi_common_flights_{args.region}.json"
    path.write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf8"
    )
