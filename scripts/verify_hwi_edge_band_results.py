"""Recompute retained group incidences and gold-standard endpoint matches; package the full evidence."""

import json
from datetime import date
from pathlib import Path
import numpy as np
import pandas as pd
from hwi_edge_band_sources import WORK, SOURCE
from hwi_directional_sources import GRID, sha
from bird_first_direction import groups_and_aliases
from match_forest_edge_surveys import groups_for, summary
from analyze_hwi_edge_distance_bands import load, band, ARMS

DOC = Path(__file__).resolve().parents[1] / "docs/railway_edges"
REGIONS = ["fr_early", "fr_late", "fi", "tw", "au", "us", "neon", "nz"]


def audit_row(r, f, groups, aliases, angles=None):
    sides = []
    loc = set()
    all_dates = []
    species_info = {}
    for k in ("along", "across"):
        ids = r["events"][k]
        v = f.loc[ids]
        geom = r["geometry"][k]
        pos = np.array(geom["xy"])
        assert (
            np.allclose(v[["lon", "lat"]].values, pos, atol=1e-9, rtol=0)
            and list(v.date) == geom["dates"]
        )
        assert (
            v.observer.nunique() == 1
            and v.year.eq(r["year"]).all()
            and set(v.cell) == {tuple(r["cell"])}
        )
        assert (
            300 <= geom["distance_m"] <= 2000
            and [band(g) for g in sorted(geom["offset_m"])] == r["bands"]
        )
        sp = [{aliases.get(s, s) for s in obs} for obs in v.species]
        counts = [
            [len((sp[0] & sp[1]) & tax), len((sp[0] | sp[1]) & tax)] for tax in groups
        ]
        assert counts == r["counts"][k]
        sides.append([i / n if n else None for i, n in counts])
        loc.update(map(tuple, pos))
        all_dates.extend(map(date.fromisoformat, geom["dates"]))
        if r["status"] == "forest_edge":
            species_info[k] = [sorted((sp[0] & sp[1]) & t) for t in groups]
        if k == "across" and angles is not None:
            assert angles[tuple(ids), r["status"]] >= 60
    assert len(loc) == r["n_locations"] and (max(all_dates) - min(all_dates)).days <= 7
    match_geom(r["geometry"]["along"], r["geometry"]["across"], r["endpoint_swap"])
    d = [a - b if a is not None and b is not None else None for a, b in zip(*sides)]
    assert d == [r["low"], r["high"]] and r["diff"] == (
        None if None in d else d[0] - d[1]
    )
    return loc, species_info


def match_geom(a, b, swap):
    perm = [1, 0] if swap else [0, 1]
    assert (
        max(a["distance_m"], b["distance_m"]) / min(a["distance_m"], b["distance_m"])
        <= 1.25
    )
    for i, j in enumerate(perm):
        assert band(a["offset_m"][i]) == band(b["offset_m"][j])
        assert abs(a["offset_m"][i] - b["offset_m"][j]) <= 250
        assert np.max(np.abs(np.array(a["cover"][i]) - b["cover"][j])) <= 0.25


def main():
    gg, aliases = groups_and_aliases(SOURCE / "bbs_replication/avonet_official.xlsx")
    record = {}
    frames = []
    wood = []
    allobs = {}
    forest_species = {}
    ledger = {}
    for region in REGIONS:
        f = pd.read_pickle(WORK / (region + "_panel.pkl")).set_index("eventID")
        assert f.index.is_unique
        xx, yy = GRID.transform(f.lon.to_numpy(), f.lat.to_numpy())
        assert f.cell.tolist() == list(
            zip(
                ((xx + 17400000) // 200000).astype(int),
                ((yy + 7400000) // 200000).astype(int),
            )
        )
        frames.append(f[["cell", "year"]])
        tax = groups_for(region, gg, aliases)
        tree = load(WORK / (region + "_wooded_points.json"))
        wood.append((region, tree["counts"]))
        angles = {
            (tuple(v["events"]), v["status"]): v["degrees"]
            for v in load(WORK / (region + "_angles.json"))
        }
        record[region] = {}
        allobs[region] = {}
        for label, suffix in [("station_axes", ""), ("crossing_angle_60", "_cross")]:
            result = load(WORK / (region + suffix + "_band_result.json"))
            for arm in ARMS:
                d = result["arms"][arm]
                for selection in [d, d["all_points_single_band"]]:
                    used = set()
                    for r in selection["observations"]:
                        loc, species = audit_row(
                            r, f, gg, tax, angles if suffix else None
                        )
                        key = {(r["year"], x) for x in loc}
                        assert not used & key
                        used.update(key)
                        if species:
                            forest_species[
                                region,
                                tuple(r["events"]["along"]),
                                tuple(r["events"]["across"]),
                            ] = species
                    assert selection["summary"] == summary(selection["observations"])
            for c in result["comparisons"].values():
                for r in c["observations"]:
                    a, b = r["left"], r["right"]
                    assert a["cell"] == b["cell"] and a["year"] == b["year"]
                    assert not audit_row(a, f, gg, tax)[0] & audit_row(b, f, gg, tax)[0]
                    dt = [
                        date.fromisoformat(d)
                        for s in (a, b)
                        for z in s["geometry"].values()
                        for d in z["dates"]
                    ]
                    assert (max(dt) - min(dt)).days <= 7
                    for i, k in enumerate(("along", "across")):
                        match_geom(
                            a["geometry"][k],
                            b["geometry"][k],
                            r["cross_endpoint_swap"][i],
                        )
                    if r["diff"] is not None:
                        assert np.isclose(r["diff"], a["diff"] - b["diff"])
            allobs[region][label] = result
            record[region][label] = dict(
                visits=result["visits"],
                cells=result["cells"],
                years=result["years"],
                arms={
                    k: {
                        kk: (
                            dict(summary=v["summary"], by_band=v["by_band"])
                            if kk == "all_points_single_band"
                            else v
                        )
                        for kk, v in x.items()
                        if kk != "observations"
                    }
                    for k, x in result["arms"].items()
                },
                comparisons={
                    k: {a: b for a, b in x.items() if a != "observations"}
                    for k, x in result["comparisons"].items()
                },
                four_way=len(result["four_way_eligible"]),
            )
        raw = load(WORK / (region + "_rail_pairs.json"))
        ledger[region] = dict(
            rail_screen=raw["counts"],
            rail_tile_versions=raw["tiles"],
            forest_pairs_before_band_matching=len(
                load(WORK / (region + "_forest.json"))
            ),
            survey_adjacent_former_points=tree["counts"],
            wooded_window_eligible_years=sorted(
                int(y) for y in f.year.unique() if y >= 2020
            ),
            point_tile_versions=tree["tiles"],
        )
    allf = pd.concat(frames)
    nz = load(WORK / "nz_visits_rebuilt.json")
    lookup = nz.pop("lookup")
    for k in set(
        v
        for r in allobs["nz"]["station_axes"]["arms"].values()
        for s in r["observations"]
        for e in s["events"].values()
        for v in e
    ):
        assert lookup[k]
    sources = {
        k: (
            sha(p)
            if p.exists()
            else (WORK / "neon_sha256.txt").read_text().strip()
            if k == "US_NEON"
            else sha(p)
        )
        for k, p in dict(
            France=SOURCE / "europe_atlas/stoc.zip",
            Finland=SOURCE / "directional_hwi/transfer/fin_species.zip",
            Taiwan=SOURCE / "birdfirst/taiwan.zip",
            Australia=SOURCE / "birdfirst/birdata.zip",
            US_NPS=SOURCE / "birdfirst/nps.csv",
            US_NEON=WORK / "neon.zip",
            New_Zealand=SOURCE / "directional_hwi/transfer/nz5.zip",
            AVONET=SOURCE / "bbs_replication/avonet_official.xlsx",
        ).items()
    }
    shared = [
        dict(region=r, along=a, across=b, sharing=z)
        for (r, a, b), z in forest_species.items()
    ]
    # The public NEON archive is large; a verified checksum is kept if the download cache was reclaimed.
    if (WORK / "neon_sha256.txt").exists():
        assert sources["US_NEON"] == (WORK / "neon_sha256.txt").read_text().strip()
    opportunities = []
    for region in REGIONS:
        for r in load(WORK / (region + "_band_opportunities.json")):
            opportunities.append(
                dict(
                    region=region,
                    cell_x=r["cell"][0],
                    cell_y=r["cell"][1],
                    year=r["year"],
                    bands="/".join(str(i + 1) for i in r["bands"]),
                    direction=r["direction"],
                    rail_status=r["rail_status"],
                    eligible_options=r["eligible_pair_combinations"],
                    closest_midpoints_km=r["nearest_midpoints_km"],
                    route=r["rail_name"],
                    forest_dates="|".join(r["forest_dates"]),
                    rail_dates="|".join(r["rail_dates"]),
                    forest_event_ids="|".join(r["forest_events"]),
                    rail_event_ids="|".join(r["rail_events"]),
                )
            )
    pd.DataFrame(opportunities).to_csv(
        DOC / "hwi_edge_distance_band_grid_opportunities.csv",
        index=False,
        encoding="utf-8-sig",
    )
    bundle = dict(
        checked_victoria=load(WORK / "au_opportunity_checked.json"),
        program_visits=len(allf),
        grid_cells=allf.cell.nunique(),
        cell_years=allf.drop_duplicates().shape[0],
        source_sha256=sources,
        source_nz_maps=[
            load(WORK / f"nz{d}_source.json") for d in ("200101", "250101")
        ],
        nz_visits=nz,
        regions=record,
        raw_support=ledger,
        neon_national=load(WORK / "neon_national_screen.json"),
        new_french_forest_check=load(WORK / "fr_control_mapcheck.json"),
        shared_forest_species=shared,
    )
    for fname, data in [
        ("hwi_edge_distance_band_support", bundle),
        ("hwi_edge_distance_band_observations", allobs),
    ]:
        (DOC / (fname + ".json")).write_text(
            json.dumps(data, ensure_ascii=False, separators=(",", ":")) + "\n",
            encoding="utf8",
        )
    print(
        "Verified",
        len(allf),
        "visits,",
        allf.cell.nunique(),
        "cells,",
        allf.drop_duplicates().shape[0],
        "cell-years",
        flush=True,
    )


if __name__ == "__main__":
    main()
