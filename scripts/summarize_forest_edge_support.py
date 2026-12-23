"""Audit the original visit lists, matching tolerances and sampled support for the directional comparisons."""

import argparse
from datetime import date
from itertools import combinations
import json
from pathlib import Path

import numpy as np
import pandas as pd
from bird_first_direction import groups_and_aliases
from compare_hwi_stoc_seasons import summarize
from forest_edge_cover import Chip
from forest_edge_inputs import rail_rows, RAIL, ARMS
from match_forest_edge_surveys import load_json, groups_for, incidence
from hwi_directional_sources import sha
from summarize_hwi_transfer import matching_controls

DOC = Path(__file__).resolve().parents[1] / "docs" / "railway_edges"


def verified_pair(row, f, groups, aliases):
    costs = {}
    dates = []
    coords = set()
    for k, geom in row["geometry"].items():
        ids = row["events"][k]
        visits = f.loc[ids]
        assert (
            visits.date.tolist() == geom["dates"] and visits.year.eq(row["year"]).all()
        )
        assert np.allclose(visits[["lon", "lat"]], geom["xy"])
        assert visits.observer.nunique() == 1 and all(
            tuple(x) == tuple(row["cell"]) for x in visits.cell
        )
        assert incidence(ids, f, groups, aliases) == row["counts"][k]
        assert 300 <= geom["distance_m"] <= 2000
        dates.extend(geom["dates"])
        coords.update(map(tuple, geom["xy"]))
        costs[k] = [d / n if n else None for d, n in row["counts"][k]]
    assert (
        len(coords) == 4
        and (date.fromisoformat(max(dates)) - date.fromisoformat(min(dates))).days <= 7
    )
    aa, bb = (row["geometry"][k] for k in ("along", "across"))
    verify_endpoints(aa, bb, swapped=row["endpoint_swap"])
    delta = [
        x - y if x is not None and y is not None else None
        for x, y in zip(costs["along"], costs["across"])
    ]
    assert delta == [row["low"], row["high"]]
    assert row["diff"] == (None if None in delta else delta[0] - delta[1])
    return coords


def verify_endpoints(a, b, swapped=None):
    assert (
        max(a["distance_m"], b["distance_m"]) / min(a["distance_m"], b["distance_m"])
        <= 1.25
    )
    assert any(
        np.abs(np.array(a["cover"]) - np.array(b["cover"])[order]).max() <= 0.25
        and np.abs(np.array(a["offset_m"]) - np.array(b["offset_m"])[order]).max()
        <= 250
        for order in (
            [[1, 0]]
            if swapped is True
            else [[0, 1]]
            if swapped is False
            else [[0, 1], [1, 0]]
        )
    )


def strict_results(region, frame, groups, aliases):
    results = {}
    rows = rail_rows(region)
    for arm in sorted(ARMS):
        chosen = [r for r in rows if r["status"] == arm]
        ok = []
        for r in chosen:
            i, j, k = r["events"]
            ev = frame.loc[[i, j, k]]
            assert ev.date.tolist() == r["dates"] and ev.observer.nunique() == 1
            assert (
                pd.to_datetime(ev.date).max() - pd.to_datetime(ev.date).min()
            ).days <= 7
            counts = [incidence([i, v], frame, groups, aliases) for v in (j, k)]
            assert [[counts[0][g], counts[1][g]] for g in (0, 1)] == r["shared_union"]
            if any(n == 0 for d in counts for _, n in d):
                continue
            lo, hi = [
                counts[0][g][0] / counts[0][g][1] - counts[1][g][0] / counts[1][g][1]
                for g in (0, 1)
            ]
            ok.append(
                dict(
                    cell=tuple(r["cell"]),
                    route=r["route"],
                    year=r["year"],
                    low=lo,
                    high=hi,
                    difference=lo - hi,
                )
            )
        results[arm] = dict(
            selected=len(chosen),
            estimable=len(ok),
            cell_weighted=summarize(pd.DataFrame(ok), ["low", "high", "difference"])
            if ok
            else None,
        )
    comparisons = {}
    for a, b in combinations(sorted(ARMS), 2):
        joint = [
            (x, y)
            for x in rows
            if x["status"] == a
            for y in rows
            if y["status"] == b and matching_controls(x, y)
        ]
        comparisons[a + "_minus_" + b] = len(joint)
    return dict(arms=results, matched_six_visit_options=comparisons)


def main(work, src, dest):
    groups, aliases = groups_and_aliases(src / "bbs_replication/avonet_official.xlsx")
    result = {}
    tiles = {}
    coverage = []
    rect = np.full((400, 400), 11, dtype="u1")
    rect[:, :200] = 2
    assert max(g.length for g in Chip(rect, 0, 4000).margins()) >= 3900
    rect[:, 200:] = 5
    assert not Chip(rect, 0, 4000).margins()
    for mode, names in (("panel", list(RAIL)), ("extra", [*RAIL, "us"])):
        inp = load_json(work / ("prelim_" + mode + ".json"))
        result[mode] = {}
        for r in names:
            prefix = r + ("_extra" if mode == "extra" else "")
            f = pd.read_pickle(work / f"{r}_{mode}.pkl").set_index("eventID")
            assert f.index.is_unique
            strict = load_json(work / (prefix + "_candidates.json"))
            disjoint = load_json(work / (prefix + "_pairs_candidates.json"))
            coverage.append(f[["cell", "year"]])
            assert len(f) == strict["counts"]["visits"] == disjoint["counts"]["visits"]
            tax = groups_for(r, groups, aliases)
            for a in (strict, disjoint):
                for k, v in a["tiles"].items():
                    tag = (
                        v["etag"]
                        if "etag" in v
                        else load_json(work / "tiles" / (k + ".json"))["etag"]
                    )
                    if k in tiles:
                        assert tiles[k] == tag
                    tiles[k] = tag
            # All post-geometry common-focal candidates are retained for inspection if any appear.
            assert not strict["candidates"], (
                "Common-focal forest support changed; recompute incidence and joint matches."
            )
            used = set()
            for z in inp[r]["rows"]:
                loc = verified_pair(z, f, groups, tax)
                keys = {(z["status"], z["year"], v) for v in loc}
                assert not used & keys
                used.update(keys)
            for d in inp[r]["comparisons"].values():
                for z in d["rows"]:
                    a, b = z["left"], z["right"]
                    assert a["cell"] == b["cell"] and a["year"] == b["year"]
                    loc1 = verified_pair(a, f, groups, tax)
                    loc2 = verified_pair(b, f, groups, tax)
                    assert not loc1 & loc2
                    days = [
                        date.fromisoformat(v)
                        for arm in [a, b]
                        for g in arm["geometry"].values()
                        for v in g["dates"]
                    ]
                    assert (max(days) - min(days)).days <= 7
                    for k in ["along", "across"]:
                        verify_endpoints(a["geometry"][k], b["geometry"][k])
                    if z["diff"] is not None:
                        assert np.isclose(z["diff"], a["diff"] - b["diff"])
            j = dict(
                visits=len(f),
                cells=f.cell.nunique(),
                cell_years=f.groupby(["cell", "year"]).ngroups,
                years=sorted(map(int, f.year.unique())),
                common_focal_forest_screen=strict["counts"],
                independent_pair_forest_screen=disjoint["counts"],
                distinct_directional_forest_pairs=len(disjoint["candidates"]),
                four_point_arms=inp[r]["arms"],
            )
            if mode == "panel":
                j["three_point_rails"] = strict_results(r, f, groups, tax)
                j["four_point_geometry_rails"] = load_json(
                    work / (r + "_rail_pairs.json")
                )["counts"]
            result[mode][r] = j
        (dest / f"nonrail_forest_edge_{mode}_observations.json").write_text(
            json.dumps(inp, ensure_ascii=False, separators=(",", ":")) + "\n",
            encoding="utf8",
        )
    raw = {
        key: dict(bytes=p.stat().st_size, sha256=sha(p))
        for key, p in {
            "France": src / "europe_atlas/stoc.zip",
            "Finland": src / "directional_hwi/transfer/fin_species.zip",
            "Australia": src / "birdfirst/birdata.zip",
            "Taiwan": src / "birdfirst/taiwan.zip",
            "USA": src / "birdfirst/nps.csv",
            "AVONET": src / "bbs_replication/avonet_official.xlsx",
        }.items()
    }
    total = pd.concat(coverage)
    out = dict(
        total_program_visits=len(total),
        distinct_grid_cells=total.cell.nunique(),
        distinct_cell_years=len(total.drop_duplicates()),
        surveys=result,
        raster_etags=tiles,
        source_archives=raw,
    )
    (dest / "nonrail_forest_edge_support.json").write_text(
        json.dumps(out, ensure_ascii=False, indent=2) + "\n", encoding="utf8"
    )
    print(
        "Checked four and eight visits, incidence, calipers, rail three-point counts and source hashes;",
        len(tiles),
        "annual tile-years",
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work", type=Path, default=Path("../forest_edge_hwi"))
    p.add_argument("--src", type=Path, default=Path(".."))
    p.add_argument("--out", type=Path, default=DOC)
    a = p.parse_args()
    main(a.work, a.src, a.out)
