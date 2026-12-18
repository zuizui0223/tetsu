"""Check dated US band encounters and vulture positions on the Pickens branch."""

import argparse
import io
import json
from itertools import pairwise
from pathlib import Path
from zipfile import ZipFile

import analyze_belgian_rail_flights as be
import networkx as nx
import pandas as pd
import shapefile
import shapely as sh
from analyze_oostende_interruption import checksum
from analyze_savannah_vulture_rail import GPS
from pyproj import Transformer
from shapely.geometry import shape
from shapely.ops import transform

PROJECT = Transformer.from_crs(4269, 32617, always_xy=True)
GPS_PROJECT = Transformer.from_crs(4326, 32617, always_xy=True)
SPLIT = pd.Timestamp("2013-04-03")


def branch(path):
    with ZipFile(path) as archive:
        streams = {
            k: io.BytesIO(
                archive.read(next(n for n in archive.namelist() if n.endswith("." + k)))
            )
            for k in ("shp", "shx", "dbf")
        }
    reader = shapefile.Reader(**streams, encoding="latin1")
    graph = nx.Graph()
    termini = []
    for record in reader.iterShapeRecords():
        if record.record.MTFCC != "R1011":
            continue
        line = shape(record.shape.__geo_interface__)
        ends = [tuple(round(a, 6) for a in line.coords[i]) for i in [0, -1]]
        if record.record.FULLNAME == "Pickens RR":
            termini.extend(ends)
        local = transform(PROJECT.transform, line)
        if (
            not graph.has_edge(*ends)
            or graph.edges[tuple(ends)]["weight"] > local.length
        ):
            graph.add_edge(
                *ends, weight=local.length, line=local, name=record.record.FULLNAME
            )
    route = nx.shortest_path(graph, min(termini), max(termini), weight="weight")
    legs = [graph[a][b] for a, b in pairwise(route)]
    if any(v["name"] not in ("Pickens RR", "") for v in legs):
        raise ValueError("Path departs from the Pickens branch")
    line = sh.union_all([v["line"] for v in legs])
    return line, len(legs), sum(v["name"] == "Pickens RR" for v in legs)


def geometry_dist(df, lon, lat, line):
    x, y = GPS_PROJECT.transform(df[lon].to_numpy(), df[lat].to_numpy())
    return sh.distance(sh.points(x, y), line)


def main(cache, band, gps, traits_path):
    tiger = cache / "pickens2012.zip"
    line, edges, named = branch(tiger)
    archive = band / "bbl21_30.zip"
    ref = next(
        f
        for f in json.loads((band / "bbl2025.json").read_bytes())["files"]
        if "_21-30" in f["name"]
    )
    md5 = checksum(archive, "md5")
    if md5 != ref["checksum"]["value"]:
        raise ValueError("Unexpected North American Banding Program archive")
    out = {
        "last_train": "2013-04-02",
        "rail": {
            "census_sha256": checksum(tiger, "sha256"),
            "length_km": line.length / 1000,
            "edges": edges,
            "named_edges": named,
        },
        "banding_md5": md5,
    }
    rows = []
    with ZipFile(archive) as z:
        for name in z.namelist():
            if not name.endswith(".csv"):
                continue
            with z.open(name) as f:
                header = f.readline()
                raw = io.BytesIO(header + b"".join(ln for ln in f if b",US-SC," in ln))
            rows.append(pd.read_csv(raw, dtype=str))
    df = pd.concat(rows, ignore_index=True).drop_duplicates("record_id")
    valid = (
        df.coordinates_precision_code.eq("0")
        & df.iso_subdivision.eq("US-SC")
        & (
            df.event_type.eq("B") & df.bird_status.ne("-")
            | df.how_obtained_code.isin(
                ["29", "52", "53", "66", "87", "88", "89", "99"]
            )
        )
    )
    df = df[valid].copy()
    df["day"] = pd.to_datetime(df.event_date, format="%m/%d/%Y", errors="coerce")
    df = (
        df[df.day.ge("2011-04-03") & df.day.lt("2015-04-03")]
        .dropna(subset=["lat_dd", "lon_dd"])
        .copy()
    )
    df["distance"] = geometry_dist(
        df.astype({"lat_dd": float, "lon_dd": float}), "lon_dd", "lat_dd", line
    )
    df["bird_id"] = df.original_band.fillna(df.band)
    lookup = pd.read_csv(band / "bbl_species.csv", dtype=str).set_index("SPECIES_ID")[
        "SCI_NAME"
    ]
    traits = pd.read_csv(traits_path, encoding="latin1").set_index("Species1")[
        "Hand-Wing.Index"
    ]
    df["species"] = df.species_id.map(lookup)
    df["HWI"] = df.species.map(traits)
    out["eligible_state_records"] = len(df)
    out["bands"] = {}
    for radius in [250, 5000]:
        obs = df[df.distance <= radius]
        table = {}
        ids = []
        for key, sub in [
            ("before", obs[obs.day < SPLIT]),
            ("after", obs[obs.day >= SPLIT]),
        ]:
            low = sub[sub.HWI.lt(21)]
            table[key] = {
                "records": len(sub),
                "birds": sub.bird_id.nunique(),
                "low_HWI_records": len(low),
                "low_HWI_birds": low.bird_id.nunique(),
                "missing_traits": int(sub.HWI.isna().sum()),
                "low_species": dict(low.species.value_counts()),
                "live_event_codes": dict(sub.event_type.value_counts()),
            }
            ids.append(set(low.bird_id.dropna()))
        table["low_birds_both_periods"] = len(set.intersection(*ids))
        out["bands"][radius] = table
    path = gps / GPS
    out["gps_md5"] = checksum(path, "md5")
    if (
        out["gps_md5"]
        != json.loads((be.DOCS / "low_hwi_savannah_results.json").read_bytes())[
            "gps_md5"
        ]
    ):
        raise ValueError("Unexpected vulture archive")
    stats = {}
    for part in pd.read_csv(
        path,
        usecols=[
            "individual-taxon-canonical-name",
            "timestamp",
            "location-long",
            "location-lat",
        ],
        chunksize=200000,
        low_memory=False,
    ):
        for sp, group in part.groupby("individual-taxon-canonical-name"):
            stat = stats.setdefault(
                sp, {"rows": 0, "first_utc": None, "last_utc": None, "within_5km": 0}
            )
            stat["rows"] += len(group)
            lo, hi = group.timestamp.min(), group.timestamp.max()
            stat["first_utc"] = min(stat["first_utc"] or lo, lo)
            stat["last_utc"] = max(stat["last_utc"] or hi, hi)
            local = group[
                group["location-long"].between(-83, -82.3)
                & group["location-lat"].between(34.5, 35.2)
            ]
            if len(local):
                stat["within_5km"] += int(
                    (
                        geometry_dist(local, "location-long", "location-lat", line)
                        <= 5000
                    ).sum()
                )
    out["vulture_gps"] = stats
    (be.DOCS / "pickens_tracking_coverage.json").write_text(
        json.dumps(out, indent=2, default=int), encoding="utf8"
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("cache", "band", "gps", "avonet"):
        p.add_argument(name, type=Path)
    a = p.parse_args()
    main(a.cache, a.band, a.gps, a.avonet)
