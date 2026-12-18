"""Read original NEON Event Core, survey effort, detections and distance measurements."""

from zipfile import ZipFile
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import json
import pandas as pd
import requests
from shapely import points
from shapely.geometry import shape
from hwi_band_download import download
from hwi_edge_band_sources import WORK, save
from bird_first_us_centerlines import FRA
from bird_first_railways import merge_lines
from hwi_transfer_frames import track_index, project_sites
from forest_edge_pair_geometry import pairs

URL = "https://biorepo.neonscience.org/portal/content/dwca/NEON-BIRD-H_DwC-A.zip"


def landbirds():
    p = download(URL, WORK / "neon.zip")
    with ZipFile(p) as z:
        e = pd.read_csv(z.open("event.csv"), low_memory=False)
        h = pd.read_csv(z.open("humboldtecologicalinventory.csv"), low_memory=False)
        d = pd.read_csv(z.open("occurrence.csv"), low_memory=False)
        m = pd.read_csv(z.open("extendedMeasurementOrFact.csv"), low_memory=False)
    states = e.set_index("eventID").stateProvince.to_dict()
    e = e[e.eventType.eq("site visit")].merge(h, on="eventID", validate="one_to_one")
    e = e[
        e.eventDurationValue.eq(6)
        & e.eventDurationUnit.eq("min")
        & e.samplingEffortValue.eq(6)
        & e.samplingProtocol.eq("Point-count Survey")
        & e.coordinateUncertaintyInMeters.le(100)
        & e.coordinateUncertaintyInMeters.gt(0)
        & e.geodeticDatum.eq("WGS84")
        & e.eventID.str.endswith("_bout_1")
        & e.samplingPerformedBy.notna()
        & e.eventDate.str[:4].between("2020", "2024")
        & e.eventRemarks.isna()
    ].copy()
    e["site"] = e.eventID.str[:4]
    e["state"] = e.site.map(states)
    d = d[d.eventID.isin(e.eventID) & d.occurrenceStatus.eq("present")].copy()
    for k in ("detectionMethod", "observerDistance"):
        values = m[m.measurementType.eq(k)].drop_duplicates(
            ["occurrenceID", "measurementValue"]
        )
        assert not values.occurrenceID.duplicated().any()
        d[k] = d.occurrenceID.map(values.set_index("occurrenceID").measurementValue)
    d["metres"] = pd.to_numeric(d.observerDistance, errors="coerce")
    f = d.detectionMethod.fillna("").str.contains("flyover", case=False)
    unknown = set(
        d.loc[
            ~f & (d.detectionMethod.isna() | d.metres.isna() | d.metres.lt(0)),
            "eventID",
        ]
    )
    e = e[~e.eventID.isin(unknown)].copy()
    d = d[
        ~f & d.metres.between(0, 100) & d.taxonRank.isin(["species", "subspecies"])
    ].copy()
    d["sp"] = d.scientificName.str.extract(r"^([A-Z][a-z-]+ [a-z-]+)", expand=False)
    species = d.groupby("eventID").sp.agg(lambda v: sorted(set(v.dropna()))).to_dict()
    e["species"] = [species.get(i, []) for i in e.eventID]
    e["year"] = e.eventDate.str[:4].astype(int)
    e = e.rename(
        columns=dict(
            eventDate="date",
            samplingPerformedBy="observer",
            decimalLatitude="lat",
            decimalLongitude="lon",
        )
    )
    e = e[
        [
            "eventID",
            "locationID",
            "date",
            "year",
            "observer",
            "lon",
            "lat",
            "species",
            "site",
            "state",
            "coordinateUncertaintyInMeters",
        ]
    ]
    save(e, "neon_all")
    save(e[e.state.eq("VA")], "neon")
    return e


def screen(item):
    site, g = item
    file = WORK / ("neon_fra_" + site + ".json")
    env = [
        g.lon.min() - 0.04,
        g.lat.min() - 0.04,
        g.lon.max() + 0.04,
        g.lat.max() + 0.04,
    ]
    query = dict(
        f="geojson",
        where="1=1",
        geometryType="esriGeometryEnvelope",
        geometry=",".join(map(str, env)),
        inSR=4326,
        outSR=4326,
        outFields="OBJECTID,FRAARCID,RROWNER1,SUBDIV,BRANCH,NET",
        returnGeometry="true",
        resultRecordCount=2000,
    )
    if not file.exists():
        r = requests.get(FRA, params=query, timeout=60)
        r.raise_for_status()
        j = r.json()
        assert "features" in j
        file.write_bytes(r.content)
    j = json.loads(file.read_bytes())
    assert not j.get("properties", {}).get("exceededTransferLimit")
    lines = defaultdict(list)
    for feat in j["features"]:
        a = feat["properties"]
        geom = shape(feat["geometry"])
        k = (
            "active"
            if a["NET"] == "M"
            else "former"
            if a["NET"] == "A"
            else "unclassified"
        )
        lines[(str(a["RROWNER1"]) + " " + str(a["SUBDIV"]), k)].extend(
            getattr(geom, "geoms", [geom])
        )
    epsg = 32600 + int((g.lon.mean() + 180) // 6) + 1
    f = project_sites(g, epsg)
    f["doy"] = pd.to_datetime(f.date).dt.dayofyear
    tracks = track_index(merge_lines(lines), epsg)
    nr = sorted(
        set(tracks[2].query(points(f.x, f.y), predicate="dwithin", distance=1000)[0])
    )
    pairs_near = pairs(f, tracks, tracks) if nr else []
    return dict(
        site=site,
        state=str(g.state.iloc[0]),
        visits=len(g),
        positions=len(g.drop_duplicates(["lon", "lat"])),
        visits_within1km=len(nr),
        map_directional_pairs=[
            dict(
                events=[f.at[v[k], "eventID"] for k in ("i", "j")],
                route=v["route"],
                direction=v["direction"],
                map_status=v["status"],
            )
            for v in pairs_near
        ],
    )


if __name__ == "__main__":
    d = landbirds()
    with ThreadPoolExecutor(4) as ex:
        result = list(ex.map(screen, list(d.groupby("site"))))
    (WORK / "neon_national_screen.json").write_text(
        json.dumps(result, indent=2), encoding="utf8"
    )
    print(
        [
            (r["site"], r["visits_within1km"], len(r["map_directional_pairs"]))
            for r in result
        ]
    )
