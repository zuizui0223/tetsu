"""Apply the disjoint-pair directional design to railways in the survey comparison cells."""

import argparse, json
from pathlib import Path
from collections import Counter, defaultdict
import numpy as np
import pandas as pd
import rasterio
from shapely.geometry import Point, box
from pyproj import Transformer
from hwi_directional_sources import sample_cover, GRID
from hwi_directional_geometry import lines, agrees
from hwi_transfer_frames import project_sites, track_index
from bird_first_direction import dated_route, make_indices, subset
from analyze_hwi_directional_sites import transects, cover_class, VALID
from forest_edge_inputs import rail_rows
from forest_edge_pair_geometry import pairs, pack_pair


def sources(src, region, epsg, sites, fr, indices):
    if region.startswith("fr"):
        return fr
    if region == "fi":
        from shapely.ops import linemerge
        from shapely.geometry import MultiLineString

        raw = json.loads((src / "directional_hwi/transfer/fin_rails.json").read_bytes())
        grouped = defaultdict(list)
        for _, status, coords in raw:
            grouped[status].append(coords)
        features = [
            (f"FI_{k}_{j}", k, g)
            for k, parts in grouped.items()
            for j, g in enumerate(linemerge(MultiLineString(parts)).geoms)
        ]
        idx = track_index(features, epsg)
        return idx, idx
    b = box(
        sites.lon.min() - 0.04,
        sites.lat.min() - 0.04,
        sites.lon.max() + 0.04,
        sites.lat.max() + 0.04,
    )
    a = subset(indices[0], b, epsg)
    return a, subset(indices[-1], b, epsg) if len(indices) > 1 else a


def query(points, work, src, memory_only=False):
    # Indexed access to native annual pixels; missing years are fetched with the same ETag-pinned reader.
    vals = {}
    by_tile = defaultdict(list)
    for y, lon, lat in points:
        zone = int((lon + 180) // 6) + 1
        band = "CDEFGHJKLMNPQRSTUVWX"[int((lat + 80) // 8)]
        by_tile[f"{zone:02}{band}_{y}"].append((y, lon, lat))
    missing = set()
    tags = {}
    for tile, keys in by_tile.items():
        f = work / "tiles" / (tile + ".tif")
        if not f.exists():
            if memory_only:
                from forest_edge_tiles import SparseTile

                with SparseTile(tile, src / "directional_hwi", memory_only=True) as ds:
                    tr = Transformer.from_crs(4326, ds.crs, always_xy=True)
                    xx, yy = tr.transform(*np.array([q[1:] for q in keys]).T)
                    vals.update(
                        (q, int(v)) for q, v in zip(keys, ds.sample_pixels(xx, yy))
                    )
                    tags[tile] = ds.etag
            else:
                missing.update(keys)
            continue
        with rasterio.open(f) as ds:
            t = Transformer.from_crs(4326, ds.crs, always_xy=True)
            xy = np.array([p[1:] for p in keys])
            xx, yy = t.transform(*xy.T)
            vals.update(
                {v: int(s[0]) for v, s in zip(keys, ds.sample(list(zip(xx, yy))))}
            )
        tags[tile] = json.loads(f.with_suffix(".json").read_bytes())["etag"]
    if missing:
        vs, meta = sample_cover(missing, src / "directional_hwi", geographic=True)
        vals.update(vs)
        tags.update(meta)
    return vals, tags


def network_frames(work, src, region):
    f = pd.read_pickle(work / (region + "_panel.pkl"))
    fr = (
        (
            lines(src / "directional_hwi/sncf_2018.geojson", True),
            lines(src / "fr_rail_history/old.json", False),
        )
        if region.startswith("fr")
        else None
    )
    ids = (
        make_indices(src / "birdfirst", "us" if region == "neon" else region)
        if region in ("au", "tw", "us", "neon")
        else None
    )
    if region == "nz":
        from shapely import STRtree

        nz = [pd.read_pickle(work / f"nz{d}_tracks.pkl") for d in ("200101", "250101")]
        ids = [(x, STRtree([g for _, _, g in x])) for x in nz]
    fin_index = None
    for cell, g in f.groupby("cell"):
        epsg = (
            2154
            if fr
            else 3067
            if region == "fi"
            else (32600 if region in ("tw", "us", "neon") else 32700)
            + int((g.lon.mean() + 180) // 6)
            + 1
        )
        if region == "fi":
            if fin_index is None:
                fin_index = sources(src, region, epsg, g, fr, ids)
            a, b = fin_index
        else:
            a, b = sources(src, region, epsg, g, fr, ids)
        sites = project_sites(g, epsg)
        yield cell, sites, epsg, a, b, fr is not None


def run(work, src, region, *, broad=False, shared_tiles=None):
    official = (
        {(r["route"], r["year"]) for r in rail_rows(region)}
        if region not in ("us", "nz", "neon")
        else set()
    )
    terms = Counter()
    allreq = set()
    pending = []
    for cell, sites, epsg, a, b, fr in network_frames(work, src, region):
        if not a[0]:
            continue
        inv = Transformer.from_crs(epsg, 4326, always_xy=True)

        def wgs(xy):
            return [tuple(round(float(z), 7) for z in inv.transform(*p)) for p in xy]

        for c in pairs(sites, a, a if region in ("tw", "nz", "us", "neon") else b):
            terms["geometry_" + c["status"]] += 1
            cuts = transects(c, a[0][c["k"]])
            if not cuts:
                continue
            # Limit Jiji's exception to the actually suspended subsection and dates, using the same historical rule.
            if fr:
                ok = all(agrees(Point(z[0]), a[1][c["k"]], b) for z in cuts)
            else:
                ok = dated_route(c, a, b, region, epsg)
            if not ok:
                continue
            if c["route"] == "890605":
                continue
            if c["status"] not in ("active", "former"):
                continue
            if (
                not broad
                and region in ("au", "tw", "fi")
                and c["status"] == "active"
                and (c["route"], c["year"]) not in official
            ):
                continue
            sm = sites.loc[[c["i"], c["j"]]]
            if any(
                (int((x + 17400000) // 200000), int((y + 7400000) // 200000)) != cell
                for x, y in [GRID.transform(*inv.transform(*cut[0])) for cut in cuts]
            ):
                continue
            h = [
                wgs(
                    [
                        (row.x + i, row.y + j)
                        for i in range(-200, 201, 100)
                        for j in range(-200, 201, 100)
                        if i * i + j * j <= 40000
                    ]
                )
                for row in sm.itertuples()
            ]
            y = int(c["year"])
            terms["survey_dated_" + c["status"]] += 1
            for hh in h:
                allreq.update((y, *p) for p in hh)
            cc = [wgs(cut) for cut in cuts] if c["status"] == "former" else []
            if cc:
                allreq.update(
                    (z, *p) for cut in cc for p in cut for z in {2017, 2018, y - 1, y}
                )
            pending.append((c, sm, h, cc))
    print(region, len(pending), len(allreq), "annual pixel requests", flush=True)
    vals, tags = query(allreq, shared_tiles or work, src, memory_only=broad)
    out = []
    histories = []
    for c, sm, h, cc in pending:
        y = int(c["year"])
        cv = []
        for hh in h:
            v = np.array([vals[(y, *p)] for p in hh])
            v = v[np.isin(v, list(VALID))]
            if len(v) < 11:
                break
            cv.append(
                [float(np.mean(v == z)) for z in (2, 5, 7)]
                + [float(np.mean(~np.isin(v, [2, 5, 7])))]
            )
        if len(cv) != 2:
            continue
        if cc:
            label, summary = cover_class(cc, vals, y)
            c["status"] = label
            if label in ("closed_former", "open_former"):
                histories.append(
                    dict(
                        route=c["route"],
                        year=y,
                        label=label,
                        center=cc[len(cc) // 2][0],
                        events=sm.eventID.astype(str).tolist(),
                        **summary,
                    )
                )
            if label not in ("closed_former", "open_former"):
                continue
        row = pack_pair(region, c, sm, cv)
        if broad:
            row["rail_evidence"] = (
                "dated_network"
                if fr or region in ("us", "neon")
                else "verified_route_year"
                if (c["route"], y) in official and c["status"] == "active"
                else "mapped_status"
            )
        out.append(row)
        terms[row["direction"] + "_" + row["status"]] += 1
    (work / (region + "_rail_pairs.json")).write_text(
        json.dumps(
            dict(counts=terms, rows=out, histories=histories, tiles=tags),
            ensure_ascii=False,
        ),
        encoding="utf8",
    )
    print(region, dict(terms), flush=True)


if __name__ == "__main__":
    from concurrent.futures import ProcessPoolExecutor

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("regions", nargs="+")
    p.add_argument("--work", type=Path, default=Path("../forest_edge_hwi"))
    p.add_argument("--src", type=Path, default=Path(".."))
    a = p.parse_args()
    with ProcessPoolExecutor(max_workers=3) as ex:
        jobs = [ex.submit(run, a.work, a.src, r) for r in a.regions]
        for job in jobs:
            job.result()
