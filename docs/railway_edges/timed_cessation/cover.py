"""Revisit mapped route cross-sections in the annual 10-m Sentinel-2 land-cover product."""
import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import hashlib
import io
import json
import math
from pathlib import Path
import zipfile

import requests
import shapefile
from shapely import line_merge
from shapely.geometry import LineString, shape
from shapely.ops import transform, unary_union, substring
from pyproj import Transformer
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry
from observations import REGIONS, YEARS

HERE = Path(__file__).resolve().parent
SERVICE = "https://ic.imagery1.arcgis.com/arcgis/rest/services/Sentinel2_10m_LandCover/ImageServer"
WORLD = Transformer.from_crs(4326, 6933, always_xy=True)
VALID = {2, 4, 5, 7, 8, 11}
OPEN = {5, 8, 11}


def cell(point):
    x, y = WORLD.transform(*point)
    return math.floor((x+17400000)/200000), math.floor((y+7400000)/200000)


def members(g):
    return list(g.geoms) if g.geom_type == "MultiLineString" else [g]


def geometries(work):
    found = defaultdict(list)
    with zipfile.ZipFile(work / "japan_rail_temporal.zip") as z:
        data = json.loads(z.read(next(p for p in z.namelist() if "UTF-8/N05-25_RailroadSection2.geojson" in p)))
    for f in data["features"]:
        p = f["properties"]
        if p["N05_002"] == "石勝線" and int(p["N05_005e"]) == 2018:
            found["JP_stop"].append(shape(f["geometry"]))
        if p["N05_002"] == "釧網線" and int(p["N05_005b"]) <= 2017 and int(p["N05_005e"]) >= 2023:
            found["JP_live"].append(shape(f["geometry"]))
        if p["N05_002"] == "三江線" and int(p["N05_005e"]) == 2017:
            found["SK_stop"].append(shape(f["geometry"]))
        if p["N05_002"] == "七尾線" and "西日本旅客鉄道" in p["N05_003"] and int(p["N05_005b"]) <= 2016 and int(p["N05_005e"]) >= 2022:
            found["SK_live"].append(shape(f["geometry"]))
    with zipfile.ZipFile(work / "sp_macro_60294") as z:
        def part(ext):
            return z.read(next(k for k in z.namelist() if k.endswith("." + ext)))
        reader = shapefile.Reader(**{k:io.BytesIO(part(k)) for k in ["dbf","shp","shx"]}, encoding="latin1")
        tf = Transformer.from_crs(part("prj").decode(), 4326, always_xy=True)
        for row in reader.iterShapeRecords():
            p = row.record.as_dict()
            if p["LINE_CODE"] == "A029" and p["CLOSURE"] == 2021:
                key = "ES_stop"
            elif p["LINE_CODE"] in ("A026","A062","A080") and p["OPENING"] <= 2019 and (
                    not p["CLOSURE"] or p["CLOSURE"] > 2023 or 0 < (p["REOPENING"] or 0) <= 2019):
                key = "ES_live"
            else:
                continue
            found[key].append(transform(tf.transform, shape(row.shape.__geo_interface__)))
    return {k:line_merge(unary_union(v)) for k,v in found.items()}


def transects(work, spacing, keys):
    geoms = geometries(work)
    output = []
    stop_km = None
    for key in keys:
        g = geoms[key]
        zone = 32600 + int((g.centroid.x+180)//6)+1
        to = Transformer.from_crs(4326, zone, always_xy=True)
        back = Transformer.from_crs(zone,4326, always_xy=True)
        if key == "JP_stop":
            stop_km = transform(to.transform,g).length/1000
            assert 15 < stop_km < 17
        if key == "JP_live":
            # Same sampled track length, centered at the crossing of the matched parallel.
            boundary_y = Transformer.from_crs(6933,4326,always_xy=True).transform(0,62*200000-7400000)[1]
            boundary = LineString([(141,boundary_y),(148,boundary_y)])
            portions = [s for s in members(g) if s.intersects(boundary)]
            assert len(portions) == 1
            ln = transform(to.transform,portions[0])
            midpoint = ln.project(transform(to.transform,portions[0].intersection(boundary)))
            span = stop_km*500
            assert ln.length >= 2*span
            start = max(0,min(midpoint-span, ln.length-2*span))
            segs = [substring(ln,start,start+2*span)]
        else:
            segs = [transform(to.transform,s) for s in members(g)]
        for line in segs:
            n = max(1,math.ceil(line.length/spacing))
            for i in range(n):
                m = (i+.5)*line.length/n
                a,b = line.interpolate(max(0,m-20)),line.interpolate(min(line.length,m+20))
                px,py = line.interpolate(m).coords[0]
                dx,dy = b.x-a.x,b.y-a.y
                d = math.hypot(dx,dy)
                if d == 0:
                    continue
                pts = [tuple(round(q,7) for q in back.transform(px-t*dy/d,py+t*dx/d)) for t in (0,-150,150)]
                if cell(pts[0]) in REGIONS[key]:
                    output.append(dict(route=key,km=line.length/1000/n,points=pts))
    return output


def query(job,cache):
    yr,pts = job
    key = str(yr)+"_"+hashlib.sha256(json.dumps(pts).encode()).hexdigest()[:20]
    path = cache / (key+".json")
    if not path.exists():
        session = requests.Session()
        session.mount("https://", HTTPAdapter(max_retries=Retry(total=4,backoff_factor=2,
                      status_forcelist=[429,500,502,503,504])))
        params = dict(f="json",geometry=json.dumps(dict(points=pts, spatialReference=dict(wkid=4326)),separators=(",",":")),
                      geometryType="esriGeometryMultipoint",returnFirstValueOnly="true",outFields="Name",
                      time=int(datetime(yr,7,1,tzinfo=timezone.utc).timestamp()*1000))
        r = session.get(SERVICE+"/getSamples",params=params,timeout=80)
        r.raise_for_status()
        samples = r.json()["samples"]
        vals = [None]*len(pts)
        for v in samples:
            i = v["locationId"]
            assert v["attributes"]["Name"].endswith("_"+str(yr)) and abs(v["resolution"]-10)<.1
            assert abs(v["location"]["x"]-pts[i][0])<1e-6 and abs(v["location"]["y"]-pts[i][1])<1e-6
            assert vals[i] is None
            vals[i] = int(v["value"]) if v["value"].isdigit() else -1
        path.write_text(json.dumps(vals))
    return yr,dict(zip(pts,json.loads(path.read_bytes()),strict=True))


if __name__ == "__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--work",required=True,type=Path)
    ap.add_argument("--spacing",type=int,choices=(100,1000),default=1000)
    ap.add_argument("--sanko",action="store_true")
    args=ap.parse_args()
    cache=args.work/"timed_cessation"/"satellite"
    cache.mkdir(parents=True,exist_ok=True)
    keys=("SK_stop","SK_live") if args.sanko else ("JP_stop","JP_live","ES_stop","ES_live")
    rows=transects(args.work,args.spacing,keys)
    jobs=[]
    maps=defaultdict(dict)
    for yr in range(2017,2026):
        pts=sorted({p for r in rows if YEARS[r["route"][:2]][0][0]<=yr<=YEARS[r["route"][:2]][-1][-1]
                    for p in r["points"]})
        jobs.extend((yr,pts[i:i+85]) for i in range(0,len(pts),85))
    print("transects",len(rows),"requests",len(jobs),flush=True)
    with ThreadPoolExecutor(6) as ex:
        for yr,part in ex.map(lambda job:query(job,cache), jobs):
            maps[yr].update(part)
    summary={}
    for route in keys:
        periods=YEARS[route[:2]]
        years=list(range(max(2017,periods[0][0]),periods[-1][-1]+1))
        n_pre=sum(y in periods[0] for y in years)
        rs=[r for r in rows if r["route"]==route]
        annual={y:dict(persist=0,flank_convergence=0,forest_infill=0,sustained_forest_infill=0,
                       one_sided_woody_advance=0,one_sided_sustained=0) for y in years}
        counts=dict(total=len(rs),total_km=sum(r["km"] for r in rs),complete=0,baseline_contrast=0,open_in_forest=0,
                    one_sided_wooded_margin=0)
        for r in rs:
            v=[tuple(maps[y][p] for p in r["points"]) for y in years]
            r["years"]=years
            r["cover"]=v
            if any(c not in VALID for s in v for c in s):
                continue
            counts["complete"]+=1
            pre=v[0]
            pre_stable=all(s==pre for s in v[:n_pre])
            if pre_stable and pre[0] in OPEN and pre[1:].count(2)==1:
                counts["one_sided_wooded_margin"]+=1
                flank=1+pre[1:].index(2)
                woody=[s[0]==s[flank]==2 for s in v]
                for i,y in enumerate(years):
                    annual[y]["one_sided_woody_advance"]+=int(woody[i])
                    annual[y]["one_sided_sustained"]+=int(i>0 and woody[i] and woody[i-1])
            if not pre_stable or pre[1]!=pre[2] or pre[0]==pre[1]:
                continue
            counts["baseline_contrast"]+=1
            forest=pre[0] in OPEN and pre[1]==2
            counts["open_in_forest"]+=int(forest)
            for index,(y,s) in enumerate(zip(years,v)):
                annual[y]["persist"]+=int(s==pre)
                annual[y]["flank_convergence"]+=int(s==(pre[1],)*3)
                annual[y]["forest_infill"]+=int(forest and s==(2,2,2))
                annual[y]["sustained_forest_infill"]+=int(forest and index>0 and s==v[index-1]==(2,2,2))
        summary[route]=dict(**counts,baseline_years=years[:n_pre],annual=annual)
    suffix="" if args.spacing==1000 else "_100m"
    if args.sanko:
        suffix+="_sanko"
    (HERE/("satellite_summary"+suffix+".json")).write_text(json.dumps(summary,indent=2))
    (HERE/("transects"+suffix+".json")).write_text(json.dumps(rows,separators=(",",":")))
    print(json.dumps(summary),flush=True)
