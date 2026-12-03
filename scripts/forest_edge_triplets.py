"""Construct nonrail directional station triplets before examining species lists."""

from pathlib import Path
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import argparse, json, math, hashlib
import numpy as np
import pandas as pd
import rasterio
import shapely
from pyproj import Transformer
from shapely import STRtree
from shapely.geometry import LineString, box
from shapely.ops import transform, substring
from scipy.spatial import cKDTree
from hwi_directional_geometry import lines, geometry_pairs
from hwi_directional_sources import GRID
from forest_edge_inputs import RAIL
from forest_edge_cover import Chip
from forest_edge_tiles import SparseTile
from forest_edge_pair_geometry import pairs, pack_pair


def railway_map(src, region):
    if region.startswith("fr"):
        a = lines(src / "directional_hwi/sncf_2018.geojson", True)[0]
        b = lines(src / "fr_rail_history/old.json", False)[0]
        return a + b, 2154
    if region == "fi":
        items = json.loads(
            (src / "directional_hwi/transfer/fin_rails.json").read_bytes()
        )
        return [LineString(x) for _, _, x in items], 4326
    keys = {"tw": ["tw20", "tw23"], "us": ["us_earlier", "us_reference"], "au": ["au"]}[
        region
    ]
    return [
        g
        for k in keys
        for _, _, g in pd.read_pickle(src / "birdfirst" / (k + "_tracks.pkl"))
    ], 4326


def cheap_triples(f):
    # Distance, date and a plausible pair of angular directions at a common station; no bird lists.
    if len(f) < 3:
        return False
    points = f[["x", "y"]].to_numpy()
    dates = f.early_date.to_numpy()
    for i, near in enumerate(cKDTree(points).query_ball_point(points, 2000)):
        vectors = points[near] - points[i]
        d = np.linalg.norm(vectors, axis=1)
        ok = (d >= 300) & (abs(dates[near] - dates[i]) <= 7)
        if sum(ok) < 2:
            continue
        lengths = d[ok]
        angles = vectors[ok] / lengths[:, None]
        good = (abs(angles @ angles.T) <= np.cos(np.pi / 6) + 1e-8) & (
            np.maximum.outer(lengths, lengths)
            <= 1.25 * np.minimum.outer(lengths, lengths)
        )
        if np.any(good):
            return True
    return False


def calculate(
    work,
    src,
    region,
    extended=False,
    pair_mode=False,
    *,
    survey_frame=None,
    rail_map=None,
    shared_tiles=None,
):
    scope = "extra" if extended else "panel"
    allsites = (
        pd.read_pickle(work / (region + "_" + scope + ".pkl"))
        if survey_frame is None
        else survey_frame
    ).drop(columns=["species"])
    ways, map_epsg = railway_map(src, region) if rail_map is None else rail_map
    index = STRtree(ways)
    ledger = Counter()
    result = []
    tile_trace = {}
    for tile, group in allsites.groupby("tile", sort=True):
        file = (shared_tiles or work) / "tiles" / (tile + ".tif")
        with (
            rasterio.open(file)
            if file.exists()
            else SparseTile(
                tile, src / "directional_hwi", memory_only=survey_frame is not None
            )
        ) as ds:
            epsg = ds.crs.to_epsg()
            assert epsg % 100 == int(tile[:2]) and ds.transform.a == 10
            project = Transformer.from_crs(4326, epsg, always_xy=True)
            inv = Transformer.from_crs(epsg, 4326, always_xy=True)
            to_map = Transformer.from_crs(4326, map_epsg, always_xy=True)
            regionbox = box(
                *to_map.transform_bounds(
                    group.lon.min() - 0.1,
                    group.lat.min() - 0.1,
                    group.lon.max() + 0.1,
                    group.lat.max() + 0.1,
                )
            )
            tr = Transformer.from_crs(map_epsg, epsg, always_xy=True)
            local = [transform(tr.transform, ways[k]) for k in index.query(regionbox)]
            rail = STRtree(local)
            f = group.copy()
            f["x"], f["y"] = project.transform(f.lon.to_numpy(), f.lat.to_numpy())
            f["early_date"] = f.doy
            f["late_date"] = f.doy
            near_ids = rail.query(
                shapely.points(f.x, f.y), predicate="dwithin", distance=1000
            )[0]
            ledger["visits"] += len(f)
            f = f.drop(f.index[np.unique(near_ids)])
            ledger["away_from_mapped_rails"] += len(f)
            f["bx"] = np.floor(f.x / 6000).astype(int)
            f["by"] = np.floor(f.y / 6000).astype(int)
            tile_info = dict(epsg=epsg, eligible_visits=len(f), chips=0)
            tiled = f.groupby(["bx", "by"])
            windows = []
            for (bx, by), core in tiled:
                # Only the focal station must lie in the core. Partners may lie up to 2 km outside it.
                xmin, ymin = bx * 6000, by * 6000
                neighborhood = f[
                    f.x.between(xmin - 2000, xmin + 8000)
                    & f.y.between(ymin - 2000, ymin + 8000)
                ]
                teams = []
                for (_, observer), g in neighborhood.groupby(["cell", "observer"]):
                    if g.index.intersection(core.index).empty:
                        continue
                    if len(g) >= 2 if pair_mode else cheap_triples(g):
                        teams.append(g)
                if not teams:
                    continue
                # Read tightly around the admitted stations, retaining >1 km search halo.
                use = pd.concat(teams)
                bounds = (
                    use.x.min() - 1500,
                    use.y.min() - 1500,
                    use.x.max() + 1500,
                    use.y.max() + 1500,
                )
                windows.append((bounds, core, teams))
            if hasattr(ds, "prefetch"):
                ds.prefetch([item[0] for item in windows])
            for bounds, core, teams in windows:
                chip = Chip.bounds(ds, bounds)
                margins = chip.margins()
                tile_info["chips"] += 1
                ledger["survey_windows"] += 1
                if not margins:
                    continue
                ledger["windows_with_forest_edge"] += 1
                # Each connected and flank-verified interface is treated as a single feature.
                targets = (
                    margins,
                    [(str(j), "edge") for j in range(len(margins))],
                    STRtree(margins),
                )
                habitats = {}
                for g in teams:
                    if pair_mode:
                        for c in pairs(g, targets, targets):
                            ids = [c["i"], c["j"]]
                            if c["i"] not in core.index and c["j"] not in core.index:
                                continue
                            if c["hi"] - c["lo"] > 2 * c["dist"]:
                                continue
                            part = substring(
                                margins[c["k"]],
                                max(0, c["lo"] - 50),
                                min(margins[c["k"]].length, c["hi"] + 50),
                            )
                            sm = g.loc[ids]
                            seg = LineString(sm[["x", "y"]].values)
                            if len(
                                rail.query(
                                    [part, seg], predicate="dwithin", distance=1000
                                )[0]
                            ):
                                continue
                            ll = list(zip(*inv.transform(*np.array(part.coords).T)))
                            xx, yy = GRID.transform(*np.array(ll).T)
                            if not all(
                                (
                                    int((x + 17400000) // 200000),
                                    int((y + 7400000) // 200000),
                                )
                                == tuple(c["cell"])
                                for x, y in zip(xx, yy)
                            ):
                                continue
                            cv = [chip.habitat(row.x, row.y) for row in sm.itertuples()]
                            if any(v is None for v in cv):
                                continue
                            mid = part.interpolate(0.5, normalized=True)
                            c.update(
                                status="forest_edge",
                                route=f"{epsg}-{int(mid.x // 5000)}-{int(mid.y // 5000)}",
                            )
                            result.append(
                                dict(
                                    pack_pair(region, c, sm, cv),
                                    tile=tile,
                                    edge_lonlat=[
                                        [round(x, 6), round(y, 6)] for x, y in ll
                                    ],
                                )
                            )
                        continue
                    candidates, located = geometry_pairs(g, targets, targets)
                    ledger["geometry_located_with_duplicates"] += located
                    for c in candidates:
                        if c["i"] not in core.index:
                            continue
                        ids = [c[k] for k in ("i", "j", "q")]
                        ledger["directional_candidates"] += 1
                        sample = g.loc[ids]
                        xy = sample[["x", "y"]].to_numpy()
                        line = margins[c["k"]]
                        low, hi = c["lo"], c["hi"]
                        # Reversals around a distant side of the same polygon do not share a local axis.
                        if hi - low > 2 * max(c["da"], c["dc"]):
                            continue
                        relevant = substring(
                            line, max(0, low - 50), min(line.length, hi + 50)
                        )
                        support = [
                            LineString(xy[[0, 1]]),
                            LineString(xy[[0, 2]]),
                            relevant,
                        ]
                        if len(
                            rail.query(support, predicate="dwithin", distance=1000)[0]
                        ):
                            continue
                        ll = list(zip(*inv.transform(*np.array(relevant.coords).T)))
                        xx, yy = GRID.transform(*np.array(ll).T)
                        if not all(
                            (
                                int((x + 17400000) // 200000),
                                int((y + 7400000) // 200000),
                            )
                            == tuple(c["cell"])
                            for x, y in zip(xx, yy)
                        ):
                            continue
                        ledger["nonrail_inside_cell"] += 1
                        for i, coord in zip(ids, xy):
                            if i not in habitats:
                                habitats[i] = chip.habitat(*coord)
                        cover = [habitats[i] for i in ids]
                        if any(v is None for v in cover):
                            continue
                        diff = abs(cover[1] - cover[2])
                        if max(diff) > 0.25:
                            continue
                        ledger["cover_matched_candidates"] += 1
                        if local:
                            idsnear, dsnear = rail.query_nearest(
                                support, return_distance=True, all_matches=False
                            )
                            sep = round(float(min(dsnear)), 1)
                        else:
                            sep = None
                        score = (
                            abs(math.log(c["da"] / c["dc"])) / math.log(1.25)
                            + c["offset_gap"] / 250
                            + float(diff.mean()) / 0.25
                        )
                        mid = relevant.interpolate(0.5, normalized=True)
                        route = f"{epsg}-{int(mid.x // 5000)}-{int(mid.y // 5000)}"
                        row = dict(
                            region=region,
                            status="forest_edge",
                            route=route,
                            cell=[int(k) for k in c["cell"]],
                            year=int(c["year"]),
                            dates=sample.date.tolist(),
                            events=sample.eventID.astype(str).tolist(),
                            xy=sample[["lon", "lat"]].values.tolist(),
                            edge_lonlat=[[round(x, 6), round(y, 6)] for x, y in ll],
                            separation_from_mapped_rail_m=sep,
                            tile=tile,
                            edge_length_m=round(line.length, 1),
                            score=score,
                            cover=[x.tolist() for x in cover],
                            distance_m=[round(c["da"], 1), round(c["dc"], 1)],
                            offset_gap_m=round(c["offset_gap"], 1),
                            team=hashlib.sha256(
                                str(sample.observer.iloc[0]).encode()
                            ).hexdigest()[:16],
                        )
                        result.append(row)
            tile_info["etag"] = (
                ds.etag
                if isinstance(ds, SparseTile)
                else json.loads(file.with_suffix(".json").read_bytes())["etag"]
            )
            tile_trace[tile] = tile_info
            print(region, tile, tile_info, dict(ledger), len(result), flush=True)
    if pair_mode:
        seen = {}
        for row in result:
            seen.setdefault(tuple(sorted(row["events"])), row)
        result = list(seen.values())
    data = dict(counts=dict(ledger), tiles=tile_trace, candidates=result)
    (
        work
        / (
            region
            + ("_extra" if extended else "")
            + ("_pairs" if pair_mode else "")
            + "_candidates.json"
        )
    ).write_text(json.dumps(data), encoding="utf8")
    return region, len(result)


if __name__ == "__main__":
    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument("--work", type=Path, default=Path("../forest_edge_hwi"))
    a.add_argument("--src", type=Path, default=Path(".."))
    a.add_argument("regions", nargs="*", default=list(RAIL))
    a.add_argument("--pairs", action="store_true")
    a.add_argument("--extended", action="store_true")
    ns = a.parse_args()
    with ProcessPoolExecutor(max_workers=3) as ex:
        futures = [
            ex.submit(calculate, ns.work, ns.src, r, ns.extended, ns.pairs)
            for r in ns.regions
        ]
        for future in futures:
            print(future.result(), flush=True)
