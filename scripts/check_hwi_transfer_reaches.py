"""Bound directionally eligible trips in the actual tree-covered reaches and at the Australian anchor."""
import argparse
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd
from pyproj import Transformer
from shapely.geometry import Point,shape

from collect_hwi_canopy_birds import EOD, BIRDATA, fetch, site_id
from hwi_directional_geometry import geometry_pairs,tangent
from hwi_directional_sources import sha,sample_cover
from analyze_hwi_directional_sites import cover_class
from verify_post_canopy_cover import observation_year
from hwi_transfer_frames import project_sites, track_index

DOCS=Path(__file__).resolve().parents[1]/"docs/railway_edges"


def analyze(job,cache,rail_dir,anchor):
    route,reach,section,year=job
    _,_,provenance,hits=fetch((route,reach,section),cache,year)
    kept=[r for _,r in hits if r["datasetKey"] in (EOD,BIRDATA) and r["eventID"]
          and (r["coordinateUncertaintyInMeters"] or 0)<=100 and
          not (route=="ZA_knysna" and r["eventDate"][:7]=="2025-12")]
    line=shape(json.loads((rail_dir/(route+".geojson")).read_bytes())["geometry"])
    zone=1+int((section["centers"][0][0]+180)//6)
    epsg=32700+zone
    src=track_index([(route,"former",line)],epsg)
    projection=Transformer.from_crs(4326,epsg,always_xy=True)
    chainages=[src[0][0].project(Point(*projection.transform(*p))) for p in section["centers"]]
    lo,hi=min(chainages),max(chainages)
    events={(r["datasetKey"],r["eventID"],r["decimalLongitude"],r["decimalLatitude"]) for r in kept}
    sites=sorted({(x,y) for _,_,x,y in events})
    counts=dict(route=route,reach=reach,year=year,source_sha256=provenance["fields_sha256"],
                query=provenance["query"],n_survey_ids=len({(d,e) for d,e,_,_ in events}),
                sites=len(sites),positions_in_span=0,geometry_all=0,geometry_in_span=0,
                anchor_in_span=False,anchor_as_focal=0)
    if not sites:return counts
    # Upper bound: give every unique survey location the same observer, day and protocol.
    f=pd.DataFrame([dict(lon=x,lat=y,date=f"{year}-06-01",year=year,observer="pooled",
                         is_anchor=site_id((x,y))==anchor) for x,y in sites])
    f=project_sites(f,epsg)
    positions=[src[0][0].project(Point(x,y)) for x,y in zip(f.x,f.y)]
    inside={i for i,s in enumerate(positions) if lo<=s<=hi}
    counts["positions_in_span"]=len(inside)
    counts["anchor_in_span"]=bool(inside & set(f.index[f.is_anchor]))
    candidates,_=geometry_pairs(f,src,src)
    counts["geometry_all"]=len(candidates)
    bounded=[r for r in candidates if all(r[k] in inside for k in ("i","j","q"))]
    counts["geometry_in_span"]=len(bounded)
    counts["anchor_as_focal"]=sum(bool(f.at[r["i"],"is_anchor"]) for r in bounded)
    return counts


def anchor_cover(section,anchor,cache,rail_dir,tiles):
    _,_,_,hits=fetch(("AU_nsw",0,section),cache,2025)
    x,y=next((r["decimalLongitude"],r["decimalLatitude"]) for _,r in hits
             if site_id((r["decimalLongitude"],r["decimalLatitude"]))==anchor)
    track=shape(json.loads((rail_dir/"AU_nsw.geojson").read_bytes())["geometry"])
    src=track_index([("AU_nsw","former",track)],32756)[0][0]
    to=Transformer.from_crs(4326,32756,always_xy=True);back=Transformer.from_crs(32756,4326,always_xy=True)
    bird=Point(*to.transform(x,y));at=src.project(bird)
    section_at=[src.project(Point(*to.transform(*p))) for p in section["centers"]]
    cuts=[]
    for s in (-200,-100,0,100,200):
        focus=src.interpolate(at+s);dx,dy=tangent(src,at+s)
        cuts.append([tuple(round(a,7) for a in back.transform(focus.x-dy*b,focus.y+dx*b))
                     for b in (0,-30,30)])
    pts=sorted({p for cut in cuts for p in cut});v,etags=sample_cover(
        {(yr,*p) for yr in (2017,2018,2023,2024) for p in pts},tiles,geographic=True)
    v.update({(2025,*p):cl for p,cl in observation_year(pts).items()})
    return dict(distance_full_track_m=src.distance(bird),projection_beyond_wooded_span_m=at-max(section_at),
                tree_cover_class_2025=cover_class(cuts,v,2025),annual_classes={
                    yr:[[v[(yr,*p)] for p in cut] for cut in cuts] for yr in (2017,2018,2023,2024,2025)},tiles=etags)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache",type=Path,required=True);p.add_argument("--rails",type=Path,required=True)
    p.add_argument("--tiles",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    orig=DOCS/"post_canopy_cover.json";data=json.loads(orig.read_bytes())
    anchor=pd.read_csv(DOCS/"post_canopy_matched_baseline.csv").query("source=='eBird'").site.unique()
    if len(anchor)!=1:raise ValueError("Expected one Australian pre/post anchor")
    jobs=[(r,i,s,y) for r,v in data["routes"].items() for i,s in enumerate(v["reaches"])
          for y in ((2017,2018,2024,2025) if r=="AU_nsw" else (2024,2025))]
    a.cache.mkdir(exist_ok=True,parents=True)
    with ThreadPoolExecutor(max_workers=4) as pool:
        rows=list(pool.map(lambda j:analyze(j,a.cache,a.rails,anchor[0]),jobs))
    audit=anchor_cover(data["routes"]["AU_nsw"]["reaches"][0],anchor[0],a.cache,a.rails,a.tiles)
    a.out.write_text(json.dumps(dict(reaches_sha256=sha(orig),australian_anchor=audit,rows=rows),indent=2)+"\n",encoding="utf8")
    print([(r["route"],r["reach"],r["year"],r["geometry_in_span"]) for r in rows])
