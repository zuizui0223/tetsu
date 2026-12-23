"""Check whether the original open-to-tree transects remained wooded in the bird year."""
import argparse
import json
from datetime import datetime, timezone
from pathlib import Path
from zipfile import ZipFile

from pyproj import Geod
from requests import Session
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

from analyze_hwi_directional_sites import DOCS, OPEN
from hwi_directional_sources import sample_cover, sha

SERVICE = "https://ic.imagery1.arcgis.com/arcgis/rest/services/Sentinel2_10m_LandCover/ImageServer/getSamples"
GEOD = Geod(ellps="WGS84")


def observation_year(points):
    session = Session()
    session.mount("https://", HTTPAdapter(max_retries=Retry(total=4, backoff_factor=1,
                  status_forcelist=(429, 500, 502, 503, 504))))
    result = {}
    for i in range(0, len(points), 35):
        batch = points[i:i+35]
        params = dict(f="json", geometryType="esriGeometryMultipoint", returnFirstValueOnly="true",
                      geometry=json.dumps(dict(points=batch, spatialReference={"wkid":4326}), separators=(",",":")),
                      interpolation="RSP_NearestNeighbor", outFields="Year,Name,OBJECTID",
                      time=int(datetime(2025,7,1,tzinfo=timezone.utc).timestamp()*1000))
        page = session.get(SERVICE, params=params, timeout=50)
        page.raise_for_status()
        samples = page.json()["samples"]
        if sorted(row["locationId"] for row in samples) != list(range(len(batch))):
            raise ValueError("Incomplete 2025 sampling response")
        for row in samples:
            if row["attributes"]["Year"] != 2025 or abs(row["resolution"]-10)>0.01:
                raise ValueError("Unexpected year or pixel size")
            result[batch[row["locationId"]]] = int(row["value"]) if row["value"].isdigit() else None
    return result


def run(cache, out):
    source = DOCS/"hwi_directional_dated_canopy.json"
    old = json.loads(source.read_bytes())
    archive = DOCS/"canopy_world"/"satellite_inputs.zip"
    if sha(archive) != old["archive_sha256"]:
        raise ValueError("Route source changed")
    transects = {}
    with ZipFile(archive) as z:
        for name in sorted(n for n in z.namelist() if n.endswith("_esri.json")):
            route = json.loads(z.read(name))
            key = route["key"]
            if key not in old["routes"]: continue
            centers = {p[0]:tuple(p[-2:]) for p in route["positions"]}
            for index, reach in enumerate(old["routes"][key]["reaches"]):
                cuts = []
                for n, center in enumerate(reach["centers"], reach["start_index"]):
                    if centers[n] != tuple(center): raise ValueError("Route coordinates changed")
                    angle = GEOD.inv(*centers[n-1], *centers[n+1])[0]
                    cuts.append([centers[n]]+[tuple(round(v,7) for v in GEOD.fwd(*center,angle+b,30)[:2])
                                              for b in (-90,90)])
                transects[key,index] = cuts
    points = sorted({p for cuts in transects.values() for cut in cuts for p in cut})
    early, tiles = sample_cover({(y,*p) for y in (2017,2018,2023,2024) for p in points}, cache, geographic=True)
    if any(old["tiles"].get(k)!=v for k,v in tiles.items()):
        raise ValueError("Baseline imagery changed")
    recent = observation_year(points)
    routes = {k:{"reaches":[]} for k,_ in sorted(transects)}
    audit = []
    for (key,index),cuts in sorted(transects.items()):
        qualified = [all(early[(y,*c[0])] in OPEN for y in (2017,2018)) and
                     all(early[(y,*p)]==2 for y in (2023,2024) for p in c) for c in cuts]
        persistent = [q and all(recent[p]==2 for p in c) for q,c in zip(qualified,cuts)]
        starts = [i for i in range(len(cuts)-4) if sum(persistent[i:i+5])>=4]
        old_reach = old["routes"][key]["reaches"][index]
        original = [i for i in range(len(cuts)-4) if sum(qualified[i:i+5])>=4]
        if len(original)!=old_reach["windows"]:
            raise ValueError("Original qualifying windows did not reproduce")
        groups = []
        for i in starts:
            if groups and i <= groups[-1][-1]+4:
                groups[-1].append(i)
            else:
                groups.append([i])
        for grp in groups:
            routes[key]["reaches"].append(dict(original_reach=index,start_index=old_reach["start_index"]+grp[0],
                    windows=len(grp),centers=[c[0] for c in cuts[grp[0]:grp[-1]+5]]))
        audit.append(dict(route=key,original_reach=index,windows_2024=len(original),windows_2025=len(starts),
                          old_qualified=qualified,trees_2025=[[recent[p] for p in c] for c in cuts]))
    out.write_text(json.dumps(dict(service=SERVICE,tree_class=2,reaches_sha256=sha(source),tiles=tiles,
                    routes=routes,audit=audit),indent=2)+"\n",encoding="utf8")


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a = p.parse_args()
    run(a.cache,a.out)
