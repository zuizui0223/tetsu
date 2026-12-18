"""Check mapped forest flanks, rail clearance and elevation at the retained French control."""

import json, math
import numpy as np
import requests
import fsspec, tifffile
from pyproj import Transformer
from shapely.geometry import shape, LineString, Point
from shapely.ops import transform, unary_union
from hwi_edge_band_sources import WORK
from analyze_hwi_edge_distance_bands import load

WFS = "https://data.geopf.fr/wfs/ows"


def features(layer, area):
    p = dict(
        service="WFS",
        version="2.0.0",
        request="GetFeature",
        typeNames=layer,
        bbox=",".join(map(str, area)) + ",EPSG:2154",
        srsName="EPSG:2154",
        outputFormat="application/json",
        count=5000,
    )
    r = requests.get(WFS, params=p, timeout=60)
    r.raise_for_status()
    j = r.json()
    if (
        not isinstance(j["numberMatched"], int)
        or j["numberReturned"] != j["numberMatched"]
    ):
        raise ValueError("Truncated WFS layer")
    return j["features"]


def worldcover(ll):
    x, y = ll[0]
    key = f"N{3 * math.floor(y / 3):02}E{3 * math.floor(x / 3):03}"
    u = f"https://esa-worldcover.s3.eu-central-1.amazonaws.com/v200/2021/map/ESA_WorldCover_10m_2021_v200_{key}_Map.tif"
    h = requests.head(u, timeout=25)
    h.raise_for_status()
    with (
        fsspec.open(
            u, block_size=262144, headers={"If-Match": h.headers["ETag"]}
        ) as hfile,
        tifffile.TiffFile(hfile) as tf,
    ):
        pg = tf.pages[0]
        x0, y0 = pg.tags["ModelTiepointTag"].value[3:5]
        dx, dy = pg.tags["ModelPixelScaleTag"].value[:2]
        decoded = {}
        out = []
        for xx, yy in ll:
            c = int((xx - x0) // dx)
            r = int((y0 - yy) // dy)
            assert 0 <= c < pg.imagewidth and 0 <= r < pg.imagelength
            k = (r // pg.tilelength) * math.ceil(
                pg.imagewidth / pg.tilewidth
            ) + c // pg.tilewidth
            if k not in decoded:
                hfile.seek(pg.dataoffsets[k])
                decoded[k] = pg.decode(hfile.read(pg.databytecounts[k]), k)[0].reshape(
                    pg.tilelength, pg.tilewidth
                )
            out.append(int(decoded[k][r % pg.tilelength, c % pg.tilewidth]))
    return u, h.headers["ETag"], out


def run(row):
    project = Transformer.from_crs(4326, 2154, always_xy=True)
    inv = Transformer.from_crs(2154, 4326, always_xy=True)
    result = {}
    for k, g in row["geometry"].items():
        edge = transform(project.transform, LineString(g["edge_lonlat"]))
        line = transform(project.transform, LineString(g["xy"]))
        support = unary_union([edge, line])
        region = support.buffer(4000).bounds
        rail = features("BDTOPO_V3:troncon_de_voie_ferree", region)
        ways = unary_union([shape(f["geometry"]) for f in rail])
        fr = features(
            "LANDCOVER.FORESTINVENTORY.V2:formation_vegetale",
            support.buffer(160).bounds,
        )
        polys = [(shape(ft["geometry"]), ft["properties"]) for ft in fr]
        ll = []
        codes = []
        for d in np.linspace(
            0, edge.length, max(2, int(np.ceil(edge.length / 50)) + 1)
        ):
            vec = np.array(
                edge.interpolate(min(edge.length, d + 25)).coords[0]
            ) - np.array(edge.interpolate(max(0, d - 25)).coords[0])
            n = np.array([-vec[1], vec[0]]) / np.linalg.norm(vec)
            origin = np.array(edge.interpolate(d).coords[0])
            for sign in (-1, 1):
                for m in (60, 100, 140):
                    pos = origin + n * sign * m
                    ll.append(inv.transform(*pos))
                    labels = [
                        str(
                            p.get("tfv")
                            or p.get("essence")
                            or p.get("code_tfv")
                            or "mapped"
                        )
                        for geom, p in polys
                        if geom.covers(Point(pos))
                    ]
                    codes.append(labels)
        url, etag, wc = worldcover(ll)
        v = np.array(wc).reshape(-1, 2, 3)
        flags = []
        for s in (0, 1):
            flags.append(
                int(
                    (
                        (np.sum(v[:, s] == 10, axis=1) >= 2)
                        & (np.sum(np.isin(v[:, 1 - s], [20, 30, 60]), axis=1) >= 2)
                    ).sum()
                )
            )
        xy = np.array(g["xy"])
        elev = requests.get(
            "https://data.geopf.fr/altimetrie/1.0/calcul/alti/rest/elevation.json",
            params=dict(
                lon="|".join(map(str, xy[:, 0])),
                lat="|".join(map(str, xy[:, 1])),
                resource="ign_rge_alti_wld",
            ),
            timeout=40,
        )
        elev.raise_for_status()
        result[k] = dict(
            wfs=WFS,
            rail_features=len(rail),
            over_1km=True if ways.is_empty else support.distance(ways) > 1000,
            rail_minimum_m_or_search_lower_bound=4000
            if ways.is_empty
            else round(min(4000, support.distance(ways)), 1),
            rail_distance_censored=ways.is_empty or support.distance(ways) > 4000,
            forest_features=len(fr),
            bdforet_flanks=codes,
            worldcover_2021_url=url,
            worldcover_etag=etag,
            worldcover_flanks=v.tolist(),
            transects=len(v),
            tree_opposed_to_grass_or_shrub=max(flags),
            station_elevations=[p["z"] for p in elev.json()["elevations"]],
        )
    return result


if __name__ == "__main__":
    rows = load(WORK / "fr_late_band_result.json")["arms"]["forest_edge"][
        "observations"
    ]
    (WORK / "fr_control_mapcheck.json").write_text(
        json.dumps([run(r) for r in rows], indent=2, ensure_ascii=False),
        encoding="utf8",
    )
