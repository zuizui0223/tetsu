"""Resolve US park survey exposures against maps bracketing the bird censuses."""
import io
import json
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from zipfile import ZipFile

import pandas as pd
import requests
import shapefile
from shapely.geometry import shape
from shapely.ops import transform
from pyproj import CRS, Transformer

from bird_first_railways import merge_lines,osm_railways

VA_2020="https://services.arcgis.com/04HiymDgLlsbhaV4/arcgis/rest/services/DRPT_AGOL_GeneralRail_May2020/FeatureServer/7"
VA_2025="https://services9.arcgis.com/9oDT7ErWemWCzvY7/arcgis/rest/services/Statewide_Rail/FeatureServer/1"
PA_ARCHIVE="https://www.pasda.psu.edu/download/padot/state/historic/PaRailLines/"


def virginia(cache,year,url):
    folder=cache/("state_va"+year);folder.mkdir(exist_ok=True)
    api=url+"/query"
    def get(q):
        response=requests.get(api,params=q,timeout=75);response.raise_for_status()
        d=response.json()
        if "error" in d:raise ValueError(d["error"])
        return d
    idfile=folder/"ids.json"
    if not idfile.exists():
        idfile.write_text(json.dumps(sorted(get(dict(where="1=1",returnIdsOnly="true",f="json"))["objectIds"])))
    ids=json.loads(idfile.read_bytes())
    def page(i):
        file=folder/f"{i}.json"
        part=ids[i:i+220]
        if not file.exists():
            res=get(dict(f="geojson",outSR=4326,returnGeometry="true",objectIds=",".join(map(str,part)),
                         outFields="OBJECTID,Rail_Type_Desc,RROwner,Subdivision"))
            if sorted(r["properties"]["OBJECTID"] for r in res["features"])!=part:raise ValueError("Incomplete Virginia rail layer")
            file.write_bytes(json.dumps(res["features"],separators=(",",":")).encode())
        return json.loads(file.read_bytes())
    groups=defaultdict(list)
    with ThreadPoolExecutor(5) as pool:
        for rows in pool.map(page,range(0,len(ids),220)):
            for f in rows:
                p=f["properties"];typ=p["Rail_Type_Desc"]
                if typ=="Tunnel" or not f.get("geometry"):continue
                state="active" if typ=="Main Line" else "former" if typ in ("Abandoned","Out of Service") else "unclassified"
                name=" ".join(str(v) for v in (p["RROwner"],p["Subdivision"]) if v)
                g=shape(f["geometry"])
                groups[name,state].extend(g.geoms if g.geom_type=="MultiLineString" else [g])
    return merge_lines(groups)


def pennsylvania(cache):
    file=cache/"PaRailLines2025_01.zip"
    if not file.exists():
        r=requests.get(PA_ARCHIVE+file.name,timeout=90);r.raise_for_status();file.write_bytes(r.content)
    groups=defaultdict(list)
    with ZipFile(file) as z:
        def stream(suffix):return io.BytesIO(z.read(next(v for v in z.namelist() if v.lower().endswith(suffix))))
        projection=Transformer.from_crs(CRS.from_wkt(stream(".prj").read().decode()),4326,always_xy=True)
        reader=shapefile.Reader(shp=stream(".shp"),shx=stream(".shx"),dbf=stream(".dbf"))
        for row in reader.iterShapeRecords(fields=["RR_OPERRR","RR_LINENAM","TRACK_TYPE"]):
            operator,name,typ=row.record
            state="active" if typ=="Main - Primary" else "former" if typ in (
                    "Abandoned - No Track","Abandoned - Track","Rail to Trail") else "unclassified"
            key=" ".join(v for v in (operator,name) if v)
            g=transform(projection.transform,shape(row.shape.__geo_interface__))
            if not (-82<g.centroid.x<-74 and 39<g.centroid.y<43):raise ValueError("Pennsylvania CRS mismatch")
            groups[key,state].extend(g.geoms if g.geom_type=="MultiLineString" else [g])
    return merge_lines(groups)


if __name__=="__main__":
    cache=Path("../birdfirst")
    # Use the 2025 official centreline as the spatial reference; the earlier map checks
    # that the *same local alignment* had the same class before each park's first census.
    old=virginia(cache,"20",VA_2020)+osm_railways(cache/"pennsylvania20.pbf")
    recent=virginia(cache,"25",VA_2025)+pennsylvania(cache)
    pd.to_pickle(old,cache/"us_earlier_tracks.pkl")
    pd.to_pickle(recent,cache/"us_reference_tracks.pkl")
    print("State rail verification",len(old),len(recent))
