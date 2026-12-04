"""Independently cross-check the retained Australian edges against state rail maps and ESA WorldCover."""

import argparse
import json
import math
from collections import Counter
from pathlib import Path

import numpy as np
import rasterio
import requests
from pyproj import Transformer
from shapely.geometry import LineString, shape
from shapely.ops import transform, unary_union
from hwi_directional_sources import sha

MAPS = {
    "Victoria": "https://services-ap1.arcgis.com/P744lA0wf4LlBZ84/ArcGIS/rest/services/Vicmap_Transport/FeatureServer/3",
    "Tasmania": "https://services.thelist.tas.gov.au/arcgis/rest/services/Public/TopographyAndRelief/MapServer/26",
}


def fetch(url, path, params=None):
    if not path.exists():
        with requests.get(url, params=params, stream=True, timeout=(30, 120)) as r:
            r.raise_for_status()
            tmp = path.with_suffix(".part")
            with tmp.open("wb") as h:
                for chunk in r.iter_content(1024 * 1024):
                    h.write(chunk)
            tmp.replace(path)
    return path


def inspect(row, work):
    ref = row["geometry"]["along"]["xy"][0]
    state = "Tasmania" if ref[1] < -40 else "Victoria"
    project = Transformer.from_crs(
        4326, 32700 + int((ref[0] + 180) // 6) + 1, always_xy=True
    )
    inverse = Transformer.from_crs(project.target_crs, 4326, always_xy=True)
    ll_bounds = unary_union(
        [
            LineString(g[key])
            for g in row["geometry"].values()
            for key in ("xy", "edge_lonlat")
        ]
    ).bounds
    x, y, X, Y = ll_bounds
    params = dict(
        f="geojson",
        where="1=1",
        geometry=f"{x - 0.12},{y - 0.12},{X + 0.12},{Y + 0.12}",
        geometryType="esriGeometryEnvelope",
        spatialRel="esriSpatialRelIntersects",
        inSR=4326,
        outSR=4326,
        outFields="*",
        returnGeometry="true",
    )
    tag = f"{state}_{row['year']}"
    file = fetch(MAPS[state] + "/query", work / (tag + "_state_rail.json"), params)
    obj = json.loads(file.read_bytes())
    if (
        "features" not in obj
        or obj.get("exceededTransferLimit")
        or obj.get("properties", {}).get("exceededTransferLimit")
    ):
        raise ValueError(str(obj)[:200])
    tracks = unary_union(
        [
            transform(project.transform, shape(f["geometry"]))
            for f in obj["features"]
            if f["geometry"]
        ]
    )
    loc = f"S{abs(3 * math.floor(ref[1] / 3)):02}E{3 * math.floor(ref[0] / 3):03}"
    key = f"ESA_WorldCover_10m_2021_v200_{loc}_Map.tif"
    root = "https://esa-worldcover.s3.eu-central-1.amazonaws.com/v200/2021/map/"
    wc = fetch(root + key, work / key)
    search = "https://explorer.dea.ga.gov.au/stac/search"
    yr = row["year"]
    query = dict(
        collections="ga_ls_landcover_class_cyear_3",
        bbox=",".join(map(str, ll_bounds)),
        datetime=f"{yr}-01-01T00:00:00Z/{yr}-12-31T23:59:59Z",
        limit=100,
    )
    catalog = json.loads(fetch(search, work / (tag + "_dea.json"), query).read_bytes())[
        "features"
    ]
    # The control and all its flanks fit one 96-km DEA tile in each retained state.
    if len(catalog) != 1:
        raise ValueError("Resolve DEA tile boundaries")
    item = catalog[0]
    asset = item["assets"]["level4"]["href"].replace(
        "s3://dea-public-data/", "https://data.dea.ga.gov.au/"
    )
    dea = fetch(asset, work / asset.rsplit("/", 1)[-1])
    result = {}
    with rasterio.open(wc) as ds, rasterio.open(dea) as other:
        to_dea = Transformer.from_crs(project.target_crs, other.crs, always_xy=True)
        for kind, g in row["geometry"].items():
            line = transform(project.transform, LineString(g["edge_lonlat"]))
            exposure = unary_union(
                [line, transform(project.transform, LineString(g["xy"]))]
            )
            rail_distance = exposure.distance(tracks) if not tracks.is_empty else None
            # A fixed grid along the actual portion nearest the two survey sites.
            samples = np.linspace(
                0, line.length, max(2, int(np.ceil(line.length / 50)) + 1)
            )
            transects = []
            dea_transects = []
            for d in samples:
                origin = np.array(line.interpolate(d).coords[0])
                angle = (
                    np.array(line.interpolate(min(line.length, d + 25)).coords[0])
                    - line.interpolate(max(0, d - 25)).coords[0]
                )
                normal = np.array([-angle[1], angle[0]]) / np.linalg.norm(angle)
                sides = []
                other_sides = []
                for sign in (-1, 1):
                    coords = origin + sign * np.array([60, 100, 140])[:, None] * normal
                    lons, lats = inverse.transform(*coords.T)
                    sides.append([int(v[0]) for v in ds.sample(zip(lons, lats))])
                    east, north = to_dea.transform(*coords.T)
                    other_sides.append(
                        [int(v[0]) for v in other.sample(zip(east, north))]
                    )
                dea_transects.append(other_sides)
                transects.append(sides)
            tallies = Counter()
            for sides in transects:
                for left in (0, 1):
                    if (
                        sum(x == 10 for x in sides[left]) >= 2
                        and sum(x in (20, 30, 60) for x in sides[1 - left]) >= 2
                    ):
                        tallies[left] += 1
            dea_tallies = Counter()
            for ss in dea_transects:
                for left in (0, 1):
                    if (
                        sum(x in {20, 27, 28, 29, 30, 31} for x in ss[left]) >= 2
                        and sum(x in {21, 32, 33, 34, 35, 36} for x in ss[1 - left])
                        >= 2
                    ):
                        dea_tallies[left] += 1
            result[kind] = dict(
                events=row["events"][kind],
                rail_distance_m=round(rail_distance, 1)
                if rail_distance is not None
                else None,
                mapped_state_rail_over_1km=rail_distance is None
                or rail_distance > 1000,
                transects=len(transects),
                consistently_oriented_tree_and_open=max(tallies.values(), default=0),
                worldcover_flanks=transects,
                dea_natural_woody_and_herbaceous=max(dea_tallies.values(), default=0),
                dea_flanks=dea_transects,
            )
    return dict(
        state=state,
        year=row["year"],
        state_rail_url=MAPS[state],
        state_rail_features=len(obj["features"]),
        dea_survey_year_url=asset,
        dea_sha256=sha(dea),
        rail_query=params["geometry"],
        state_rail_response_sha256=sha(file),
        worldcover_url=root + key,
        worldcover_sha256=sha(wc),
        measurements=result,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work", type=Path, default=Path("../forest_edge_hwi"))
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("files", nargs="+", type=Path)
    args = p.parse_args()
    rows = []
    for path in args.files:
        data = json.loads(path.read_bytes())
        for r in data["au"]["rows"]:
            if r["status"] == "forest_edge":
                rows.append(inspect(r, args.work))
    args.out.write_text(
        json.dumps(rows, ensure_ascii=False, indent=2) + "\n", encoding="utf8"
    )
    for r in rows:
        print(
            r["state"],
            [
                (
                    d,
                    v["rail_distance_m"],
                    v["consistently_oriented_tree_and_open"],
                    v["transects"],
                )
                for d, v in r["measurements"].items()
            ],
        )
