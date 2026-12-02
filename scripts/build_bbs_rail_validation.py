"""Reconstruct the frozen landscape frame and independent BBS route incidences."""
import argparse
from collections import Counter, defaultdict
import gzip
import hashlib
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd
from pyproj import Geod, Transformer
import requests
from build_plant_bird_bridge import indexed, overlap

DOCS = Path(__file__).resolve().parents[1] / "docs" / "railway_edges"
YEARS = (2023, 2024, 2025)
SOURCE = "https://www.sciencebase.gov/catalog/item/6a0b0b0ab66b0188da36aedd?format=json"
AVONET = "https://ndownloader.figshare.com/files/34480856"
FILES = ("Routes.csv", "Weather.csv", "SpeciesList.csv", "50-StopData.zip")
CONTEXT = ["horizontal", "mean_bio1", "diff_bio1", "mean_tree_consensus_fullcell",
           "diff_tree_consensus_fullcell", "mean_log_road_density", "diff_log_road_density"]
CROSS = ["cross_active_normal", "cross_inactive_normal"]
ROUTE = ["CountryNum", "StateNum", "Route"]


def get_file(path, url):
    if not path.exists():
        r = requests.get(url, timeout=180)
        r.raise_for_status()
        temp = path.with_suffix(".partial")
        temp.write_bytes(r.content)
        temp.replace(path)
    return path


def write_compressed(path, data):
    path.write_bytes(gzip.compress(json.dumps(data, separators=(",", ":"), allow_nan=False).encode(), mtime=0))


def landscape(archives):
    frame = archives / "bird537.zip"
    assert hashlib.sha256(frame.read_bytes()).hexdigest() == "808f304ca21276b6c0f76d8ee4ed802d68a7b2088f7e099c8ff72e0f5f5b5f6f"
    with ZipFile(frame) as z:
        rows = json.loads(z.read("frozen_hwi_537_frame.json"))["years"]
    reach_file = archives / "network_reach.json"
    reach = {(tuple(r["a"]), tuple(r["b"])): r for r in json.loads(reach_file.read_bytes())["edges"]}
    birds_file = archives.parent / "global_edge" / "bird-conditional-hwi-pairs" / "bird_conditional_hwi_pairs.json"
    bird_hash = hashlib.sha256(birds_file.read_bytes()).hexdigest()
    bridge = json.loads(gzip.decompress((DOCS / "plant_bird_bridge_inputs.json.gz").read_bytes()))
    assert bird_hash == bridge["source_files"][birds_file.name]
    guilds = json.loads(birds_file.read_bytes())["pairs"]
    result = []
    for year in YEARS:
        by_edge = indexed(guilds[str(year)])
        for r in rows[str(year)]:
            k = (tuple(r["a"]), tuple(r["b"]))
            obs = dict(edge=k, year=year, block=[r["continent"], *r["block"]],
                       photo_difference=-r["difference_jaccard"])
            g = by_edge[k]["guilds"]
            obs.update(photo_low=overlap(g["low_HWI"]), photo_high=overlap(g["high_HWI"]))
            assert abs(obs["photo_low"]-obs["photo_high"]-obs["photo_difference"]) < 1e-12
            obs.update({v: r[v] for v in CONTEXT + CROSS})
            if k in reach:
                for name in ("active", "inactive"):
                    v = reach[k][name + "_normal"]
                    assert int(v["crossings"] > 0) == r["cross_" + name + "_normal"]
                    obs[name + "_reach"] = np.log1p(v["reach_km"])
            result.append(obs)
    write_compressed(DOCS / "bbs_landscape_frame.json.gz", dict(
        frame_sha256=hashlib.sha256(frame.read_bytes()).hexdigest(),
        reach_sha256=hashlib.sha256(reach_file.read_bytes()).hexdigest(), bird_guild_sha256=bird_hash, rows=result))


def supported_routes(work):
    routes = pd.read_csv(work / "Routes.csv", encoding="latin1")
    weather = pd.read_csv(work / "Weather.csv", encoding="latin1", low_memory=False)
    weather = weather[weather.Year.isin(YEARS) & weather.RunType.eq(1)].copy()
    assert not weather.duplicated(ROUTE + ["Year"]).any()
    runs = weather.merge(routes[ROUTE + ["Latitude", "Longitude"]], on=ROUTE, validate="many_to_one")
    geo = Transformer.from_crs(4326, 6933, always_xy=True)
    geod = Geod(ellps="WGS84")
    lon, lat = runs.Longitude.to_numpy(), runs.Latitude.to_numpy()

    def cells(lon, lat):
        x, y = geo.transform(lon, lat)
        return np.floor((np.column_stack([x, y]) + [17400000, 7400000]) / 200000).astype(int)

    center = cells(lon, lat)
    valid = np.ones(len(runs), dtype=bool)
    for bearing in (0, 90, 180, 270):
        x, y, _ = geod.fwd(lon, lat, np.full(len(lon), bearing), np.full(len(lon), 9000))
        valid &= (cells(x, y) == center).all(axis=1)
    runs["cell"] = list(map(tuple, center.tolist()))
    runs = runs.loc[valid].copy()
    runs = runs[runs.groupby(ROUTE).Year.transform("size") == 3]
    assert runs.ObsN.notna().all()
    n_before = len(runs)
    votes = runs.groupby(["ObsN", "cell"]).size().reset_index(name="votes")
    assign = votes.sort_values(["ObsN", "votes", "cell"], ascending=[True, False, True]).drop_duplicates("ObsN")
    runs = runs.merge(assign[["ObsN", "cell"]], on=["ObsN", "cell"], validate="many_to_one")
    runs = runs[runs.groupby(ROUTE).Year.transform("size") == 3]
    assert runs.groupby("ObsN").cell.nunique().max() == 1
    return runs, dict(official_run_years=len(weather), interior_complete_route_years=n_before,
                      observer_disjoint_complete_route_years=len(runs))


def collect(work):
    work.mkdir(parents=True, exist_ok=True)
    meta = json.loads(get_file(work / "source.json", SOURCE).read_bytes())
    receipts = {}
    for f in meta["files"]:
        if f["name"] not in FILES:
            continue
        p = get_file(work / f["name"], f["url"])
        md5 = hashlib.md5(p.read_bytes()).hexdigest()
        assert f["checksum"] == {"type": "MD5", "value": md5}, p.name
        receipts[p.name] = md5
    assert set(receipts) == set(FILES)
    trait_file = get_file(work / "avonet_official.xlsx", AVONET)
    assert hashlib.md5(trait_file.read_bytes()).hexdigest() == "1445afdcfb6df784010c2ca034544bc8"
    trait = pd.read_excel(trait_file, sheet_name="AVONET1_BirdLife",
                          usecols=["Species1", "Hand-Wing.Index"]).dropna()
    tax = pd.read_csv(work / "SpeciesList.csv", encoding="latin1")
    tax["name"] = tax.Genus.str.strip() + " " + tax.Species.str.strip()
    resolved = tax.merge(trait, left_on="name", right_on="Species1", validate="many_to_one")
    groups = resolved.set_index("AOU")["Hand-Wing.Index"].lt(21).to_dict()
    names = resolved.set_index("AOU").name.to_dict()
    runs, audit = supported_routes(work)
    geo = json.loads(gzip.decompress((DOCS / "bbs_landscape_frame.json.gz").read_bytes()))
    cells = {tuple(c) for r in geo["rows"] if r["block"][0] == "North America" for c in r["edge"]}
    runs = runs[runs.cell.isin(cells)]
    counts = Counter(runs[runs.Year == YEARS[0]].cell)
    runs = runs[runs.cell.map(counts) >= 2].copy()
    selected = set(runs.RouteDataID)
    pieces = []
    stops = [f"Stop{i}" for i in range(1, 11)]
    with ZipFile(work / "50-StopData.zip") as z:
        for entry in sorted(n for n in z.namelist() if n.lower().endswith(".csv")):
            with z.open(entry) as f:
                for chunk in pd.read_csv(f, usecols=["RouteDataID", "Year", "AOU", *stops], chunksize=100000):
                    part = chunk[chunk.RouteDataID.isin(selected)]
                    assert part.Year.isin(YEARS).all()
                    part = part.loc[part[stops].gt(0).any(axis=1), ["RouteDataID", "AOU"]]
                    if not part.empty:
                        pieces.append(part)
    records = pd.concat(pieces, ignore_index=True).drop_duplicates()
    assert selected == set(records.RouteDataID), "Run with no positive native detection on the first ten stops"
    found = records[records.AOU.isin(names)].copy()
    found["name"] = found.AOU.map(names)
    found["low"] = found.AOU.map(groups)
    found = found.merge(runs[["RouteDataID", "cell", "Year"]], on="RouteDataID", validate="many_to_one")
    tally = found.drop_duplicates(["RouteDataID", "name"]).groupby(["cell", "Year", "low", "name"]).size()
    bins = defaultdict(lambda: {"low": {}, "high": {}})
    for (c, y, low, name), n in tally.items():
        bins[c, int(y)]["low" if low else "high"][name] = int(n)
    rows = [dict(cell=c, year=int(y), routes=int(len(g)), **bins[c, int(y)])
            for (c, y), g in runs.groupby(["cell", "Year"])]
    unlinked = records[~records.AOU.isin(names)].groupby("AOU").size().sort_values(ascending=False)
    lookup = tax.set_index("AOU")
    audit.update(route_years_on_focal_cells=len(runs), routes=len(runs)//3, focal_cells=runs.cell.nunique(),
                 observers=runs.ObsN.nunique(), all_detected_codes=records.AOU.nunique(),
                 matched_codes=found.AOU.nunique(), matched_species=found.name.nunique(),
                 low_species=found[found.low].name.nunique(), high_species=found[~found.low].name.nunique(),
                 detected_route_code_rows=len(records), matched_route_code_rows=len(found),
                 unlinked_codes=[dict(aou=int(k), label=lookup.loc[k, "English_Common_Name"],
                                      route_year_records=int(v)) for k, v in unlinked.items()])
    write_compressed(DOCS / "bbs_cell_incidences.json.gz", dict(
        source=SOURCE, source_md5=receipts, trait_sha256=hashlib.sha256(trait_file.read_bytes()).hexdigest(),
        audit=audit, rows=rows))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cache", type=Path)
    p.add_argument("--landscape-archives", type=Path, help="Rebuild the checked-in frame from the original two archives")
    args = p.parse_args()
    if args.landscape_archives:
        landscape(args.landscape_archives)
    collect(args.cache)
