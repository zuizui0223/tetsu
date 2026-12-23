"""Compare GPS movements alongside TIGER railways and paired local reference lines."""
import argparse
import hashlib
import io
import json
import math
from pathlib import Path
import zipfile

import numpy as np
import pandas as pd
from pyproj import Transformer
import shapefile
import shapely as sh
from shapely.geometry import shape
from shapely.ops import substring, transform

from analyze_belgian_rail_flights import DOCS, bouts, parts, source_file


GPS = "Black Vultures and Turkey Vultures Southeastern USA.csv"
GPS_URL = "https://datarepository.movebank.org/server/api/core/bitstreams/55b3fc82-7a6c-43f5-a222-eafb11bde4cb/content"
TIGER = "https://www2.census.gov/geo/tiger/TIGER2015/EDGES/tl_2015_{}_edges.zip"
COUNTIES = ("13033", "13245", "45003", "45005", "45011")
PROJECT = Transformer.from_crs(4269, 32617, always_xy=True)
GPS_PROJECT = Transformer.from_crs(4326, 32617, always_xy=True)
SPECIES = {"Coragyps atratus": 14.3, "Cathartes aura": 26.9}
SIDES = ("rail", "left", "right")


def checksum(path, algorithm):
    h = hashlib.new(algorithm)
    with path.open("rb") as source:
        for block in iter(lambda: source.read(2**20), b""):
            h.update(block)
    return h.hexdigest()


def railway_reaches(work):
    edges = {}
    for county in COUNTIES:
        with zipfile.ZipFile(work / (county + ".zip")) as z:
            base = next(n[:-4] for n in z.namelist() if n.endswith(".shp"))
            reader = shapefile.Reader(
                shp=io.BytesIO(z.read(base + ".shp")), dbf=io.BytesIO(z.read(base + ".dbf")),
                shx=io.BytesIO(z.read(base + ".shx")), encoding="latin1",
            )
            for record in reader.iterShapeRecords():
                if record.record["RAILFLG"] == "Y":
                    edges[record.record["TLID"]] = transform(PROJECT.transform, shape(record.shape.__geo_interface__))
    network = sh.union_all(list(edges.values()))
    merged = sh.line_merge(network)
    near_rail = network.buffer(250)
    result = []
    candidates = 0
    length = {s: 0. for s in SIDES}
    for branch in parts(merged, minlen=1000):
        if tuple(branch.coords[0]) > tuple(branch.coords[-1]):
            branch = sh.reverse(branch)
        n = max(1, math.ceil(branch.length / 2000))
        for k in range(n):
            center = substring(branch, k / n, (k + 1) / n, normalized=True)
            geos = {"rail": [center]}
            for side, displacement in (("left", 500), ("right", -500)):
                offset = center.offset_curve(displacement)
                geos[side] = parts(offset.difference(near_rail), minlen=100)
            lengths = {s: sum(g.length for g in geos[s]) for s in SIDES}
            candidates += 1
            if min(lengths.values()) < 0.8 * center.length:
                continue
            result.append(geos)
            for s in SIDES:
                length[s] += lengths[s]
    return result, {"input_edge_ids": len(edges), "network_km": network.length / 1000,
                    "candidate_reaches": candidates, "eligible_reaches": len(result),
                    "eligible_km": {s: length[s] / 1000 for s in SIDES}}


def movement_steps(df):
    raw_rows = len(df)
    df = df.rename(columns={"individual-local-identifier": "bird", "tag-local-identifier": "tag"})
    df["time"] = pd.to_datetime(df.timestamp, format="mixed", utc=True).dt.tz_localize(None)
    df = df.dropna(subset=["time", "bird", "tag"]).sort_values(["bird", "time"])
    df = df.drop_duplicates(["bird", "time", "tag", "location-long", "location-lat"])
    good = (df.visible.eq(True) & ~df["manually-marked-outlier"].eq(True)
            & df["sensor-type"].eq("gps") & df["gps:satellite-count"].ge(4)
            & df["gps:hdop"].gt(0) & df["gps:hdop"].le(5)
            & ~df.duplicated(["bird", "time"], keep=False))
    x, y = GPS_PROJECT.transform(df["location-long"].to_numpy(), df["location-lat"].to_numpy())
    u = np.roll(x, -1)
    v = np.roll(y, -1)
    distance = np.hypot(u - x, v - y)
    dt = (df.time.shift(-1) - df.time).dt.total_seconds()
    same = df.bird.eq(df.bird.shift(-1)) & df.tag.eq(df.tag.shift(-1))
    short = same & good & good.shift(-1, fill_value=False) & dt.between(5, 300)
    eligible = short & (distance >= 50) & (distance <= 1000) & (distance / dt).between(3, 35)
    work = pd.DataFrame(dict(time=df.time, bird=df.bird, quarter=df.time.dt.to_period("Q").astype(str),
                             tag=df.tag, end_time=df.time.shift(-1), x=x, y=y, u=u, v=v, length=distance))
    return work.loc[eligible].reset_index(drop=True), {
        "raw_rows": raw_rows, "deduplicated_timed_rows": len(df), "birds_in_rows": int(df.bird.nunique()),
        "short_quality_pairs": int(short.sum()), "flight_pairs": int(eligible.sum()),
        "start": str(df.time.min().date()), "end": str(df.time.max().date()),
    }


def all_bouts(steps, reaches):
    points = sh.points(steps.x.to_numpy(), steps.y.to_numpy())
    collected = []
    for side in SIDES:
        lines = [line for geo in reaches for line in geo[side]]
        reach_id = [i for i, geo in enumerate(reaches) for line in geo[side]]
        idx = sh.STRtree(lines).query_nearest(points, max_distance=250, all_matches=False)
        assignments = pd.DataFrame({"row": idx[0], "reach": np.asarray(reach_id)[idx[1]]})
        for key, subgroup in assignments.groupby("reach"):
            b = bouts(steps.iloc[subgroup.row].reset_index(drop=True), reaches[key][side])
            if len(b):
                b["reach"] = key
                b["side"] = side
                collected.append(b)
    return pd.concat(collected, ignore_index=True)


def summarize(b, metric):
    group_keys = ["bird", "quarter", "reach"]
    strata = b.groupby(group_keys + ["side"])[metric].mean().unstack().reindex(columns=SIDES)
    common = strata.dropna().copy()
    common["reference"] = (common.left + common.right) / 2
    common["difference"] = common.rail - common.reference
    by_bird = common.groupby(level=["bird", "quarter"]).mean().groupby(level="bird").mean()
    summary = {"birds": len(by_bird), "bird_quarters": len(common.groupby(level=["bird", "quarter"])),
               "reach_bird_quarters": len(common), "reaches": common.index.unique("reach").size,
               "positive_birds": int(by_bird.difference.gt(0).sum()),
               "observed_bouts": {k: int(b[b.side.eq(k)][metric].notna().sum()) for k in SIDES},
               "matched_bouts": {}}
    for side in SIDES:
        local = b[b.side.eq(side)].set_index(group_keys)
        summary["matched_bouts"][side] = int(local.loc[local.index.isin(common.index), metric].notna().sum())
    for k in ("rail", "reference", "difference"):
        summary[k] = float(by_bird[k].mean()) if len(by_bird) else None
    interval = None
    if len(by_bird) >= 5:
        rng = np.random.default_rng(20261202)
        draws = rng.choice(by_bird.difference, (3999, len(by_bird)), replace=True).mean(axis=1)
        interval = np.quantile(draws, [0.025, 0.975]).tolist()
    summary["bird_bootstrap95"] = interval
    return summary, set(zip(common.index.get_level_values("reach"), common.index.get_level_values("quarter")))


def main(work, download):
    work.mkdir(parents=True, exist_ok=True)
    source_file(work / GPS, GPS_URL, download)
    digest = checksum(work / GPS, "md5")
    if digest != "cc655eda8daca9ddd8c583ef87b44268":
        raise ValueError("GPS file does not match the published archive checksum")
    for county in COUNTIES:
        source_file(work / (county + ".zip"), TIGER.format(county), download)
    reaches, info = railway_reaches(work)
    out = {"gps_md5": digest, "tiger2015_sha256": {c: checksum(work / (c + ".zip"), "sha256") for c in COUNTIES},
           "geometry": info, "species": {}}
    keys = {}
    cols = ["timestamp", "individual-local-identifier", "tag-local-identifier", "location-long", "location-lat",
            "visible", "manually-marked-outlier", "sensor-type", "individual-taxon-canonical-name",
            "gps:hdop", "gps:satellite-count"]
    source = pd.read_csv(work / GPS, usecols=cols, low_memory=False)
    for species, hwi in SPECIES.items():
        df = source[source["individual-taxon-canonical-name"].eq(species)].copy()
        steps, source_counts = movement_steps(df)
        b = all_bouts(steps, reaches)
        values = dict(hwi=hwi, source=source_counts)
        for metric in ("alignment", "crossing"):
            values[metric], keys[species, metric] = summarize(b, metric)
        out["species"][species] = values
    out["shared_reach_quarters"] = {
        k: len(set.intersection(*(keys[s, k] for s in SPECIES))) for k in ("alignment", "crossing")
    }
    (DOCS / "low_hwi_savannah_results.json").write_text(json.dumps(out, indent=2, allow_nan=False), encoding="utf8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("--download", action="store_true")
    args = parser.parse_args()
    main(args.work, args.download)
