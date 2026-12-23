"""Identify contemporary open controls inside the actual Australian canopy-case cell."""
import argparse
import json
from pathlib import Path
from zipfile import ZipFile

from pyproj import Transformer
from shapely.geometry import Point,LineString,shape
from shapely.ops import transform

from analyze_hwi_directional_sites import OPEN
from hwi_directional_sources import GRID
from hwi_transfer_frames import australian_visits
from verify_post_canopy_cover import observation_year
from check_hwi_transfer_reaches import analyze

DOCS=Path(__file__).resolve().parents[1]/"docs/railway_edges"


def cell(x,y):
    gx,gy=GRID.transform(x,y)
    return int((gx+17400000)//200000),int((gy+7400000)//200000)


def main(cache):
    case=json.loads((DOCS/"post_canopy_cover.json").read_bytes())["routes"]["AU_nsw"]["reaches"][0]["centers"]
    target=cell(*case[0])
    with ZipFile(DOCS/"canopy_world/satellite_inputs.zip") as z:
        route=json.loads(z.read("AU_nsw_esri.json"))
    history=[route["years"].index(y) for y in (2017,2018,2023,2024)]
    positions=route["positions"]
    open_ids={i for i,(p,cl) in enumerate(zip(positions,route["classes"])) if
              tuple(p[1:3])==target and all(cl[k][0]=="O" for k in history)}
    points={i:tuple(positions[i][-2:]) for i in open_ids}
    obs=observation_year(sorted(points.values()))
    known={i for i,p in points.items() if obs[p] in OPEN}
    runs=[]
    for i in range(len(positions)-4):
        if not all(tuple(p[1:3])==target for p in positions[i:i+5]):continue
        if len(known.intersection(range(i,i+5)))<4:continue
        if runs and i<=runs[-1][-1]+4:runs[-1].append(i)
        else:runs.append([i])
    project=Transformer.from_crs(4326,32756,always_xy=True)
    def line(coords):return transform(project.transform,LineString(coords))
    track=line(shape(json.loads((cache/"AU_nsw.geojson").read_bytes())["geometry"]).coords)
    treated=line(case)
    visits,_=australian_visits(cache)
    visits=visits[visits.year.isin([2024,2025])].copy()
    controls=[]
    for r in runs:
        coords=[s[-2:] for s in positions[r[0]:r[-1]+5]]
        segment=line(coords)
        if segment.distance(treated)<2000:continue  # Keep 1 km search buffers separate.
        start,end=sorted(track.project(Point(p)) for p in (segment.coords[0],segment.coords[-1]))
        data=[]
        for v in visits.itertuples():
            p=Point(*project.transform(v.lon,v.lat))
            if cell(v.lon,v.lat)==target and p.distance(track)<=1000 and start<=track.project(p)<=end:
                data.append(v)
        fixed=[s for s in data if s.protocol=="2ha, 20 minute search"]
        geometry=[analyze(("AU_nsw",r[0],{"centers":coords},y),cache,cache,"") for y in (2024,2025)]
        controls.append(dict(start_index=r[0],end_index=r[-1]+4,
                    distance_to_case_m=round(segment.distance(treated),1),span_m=round(segment.length,1),
                    birdata_visits=len(data),fixed_visits=len(fixed),fixed_sites=len({(s.lon,s.lat) for s in fixed}),
                    public_survey_geometry=geometry))
    other={}
    for name in ("AU_casino_kyogle","AU_byron"):
        d=json.loads((cache/(name+".geojson")).read_bytes())
        locs=list(shape(d["geometry"]).coords)
        other[name]=dict(km=d["km"],cells=sorted({cell(*p) for p in locs}))
    out=dict(target_cell=target,case_reaches=1,active_lines=other,open_controls=controls,
             classes_2025_by_index={i:obs[p] for i,p in sorted(points.items())})
    (DOCS/"hwi_transfer_australian_cell.json").write_text(json.dumps(out,indent=2)+"\n",encoding="utf8")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("cache",type=Path)
    main(p.parse_args().cache)
