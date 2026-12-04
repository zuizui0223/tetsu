"""Search entire survey-rich cells for mapped open-to-tree transitions, including unsurveyed reaches."""
import argparse
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
from pyproj import Transformer
from shapely.geometry import Point, box
from shapely import STRtree, points

from analyze_hwi_directional_sites import cover_class, transects
from bird_first_direction import DOC, consistent, make_indices, save, subset
from hwi_directional_sources import GRID, sample_cover
from hwi_transfer_frames import project_sites


def scan(cache, tiles, region, start_rank, number, au_frame):
    frame=project_sites(pd.read_pickle(cache/(region+"_events.pkl")),4326)
    if region=="au":
        protocol="5 minute point search" if au_frame=="point" else "2ha, 20 minute search"
        frame=frame[frame.protocol.eq(protocol)]
    unique=frame.drop_duplicates(["lon","lat"])
    ordered=unique.groupby("cell").size().sort_values(ascending=False)
    indexes=make_indices(cache,region);invgrid=Transformer.from_crs(6933,4326,always_xy=True)
    all_rows=[]; summary=[]; metadata={}
    for cell,n in ordered.iloc[start_rank-1:start_rank-1+number].items():
        gx,gy=200000*cell[0]-17400000,200000*cell[1]-7400000
        area=box(*invgrid.transform(gx,gy),*invgrid.transform(gx+200000,gy+200000))
        cell_visits=frame[frame.cell.map(lambda c:c==cell)]
        year=int(cell_visits.year.max())
        sites=cell_visits[cell_visits.year.eq(year)]
        epsg=(32700 if region=="au" else 32600)+int((area.centroid.x+180)//6)+1
        tr=Transformer.from_crs(epsg,4326,always_xy=True)
        src=subset(indexes[0],area.buffer(.015),epsg)
        after=subset(indexes[1],area.buffer(.015),epsg) if len(indexes)>1 else src
        sites=project_sites(sites,epsg)
        birdpoints=STRtree(points(sites.x,sites.y))
        windows=[]
        for k,(route,status) in enumerate(src[1]):
            if status!="former":continue
            line=src[0][k]
            for lo in np.arange(0,line.length-499.999,500):
                bounds=[Point(tr.transform(*line.interpolate(p).coords[0])) for p in (lo,lo+500)]
                if not all(area.covers(pt) for pt in bounds):continue
                cuts=transects(dict(lo=lo,hi=lo+500),line)
                if not consistent(cuts,status,src,after):continue
                center=Point(cuts[2][0])
                # Distance from the window centre to an actual visit in that reference year.
                nearest=float(birdpoints.query_nearest(center,return_distance=True)[1].min())
                cuts=[[tuple(round(x,7) for x in tr.transform(*p)) for p in cut] for cut in cuts]
                windows.append(dict(route=route,cuts=cuts,bird_distance_m=round(nearest)))
        # Screen on current woody cover, then agree on both historical and both recent years.
        keys={(year,*c[0]) for w in windows for c in w["cuts"]}
        print(region,cell,"whole-cell windows",len(windows),flush=True)
        end,etag=sample_cover(keys,tiles,geographic=True) if keys else ({},{})
        metadata.update(etag)
        potential=[w for w in windows if sum(end[(year,*c[0])]==2 for c in w["cuts"])>=4]
        # Early open centres remove baseline forest before downloading flanking pixels.
        keys={(2017,*c[0]) for w in potential for c in w["cuts"]}
        base,etag=sample_cover(keys,tiles,geographic=True) if keys else ({},{})
        metadata.update(etag)
        potential=[w for w in potential if sum(end[(year,*c[0])]==2 and base[(2017,*c[0])] in (5,8,11) for c in w["cuts"])>=4]
        keys={(y,*p) for w in potential for c in w["cuts"] for p in c for y in (2017,2018,year-1,year)}
        vals,etag=sample_cover(keys,tiles,geographic=True) if keys else ({},{})
        metadata.update(etag);closed=[]
        for w in potential:
            label,diag=cover_class(w["cuts"],vals,year)
            if label=="closed_former":
                closed.append(dict(cell=cell,year=year,route=w["route"],center=w["cuts"][2][0],
                              bird_distance_m=w["bird_distance_m"],**diag))
        summary.append(dict(cell=cell,positions=int(n),year=year,screened=len(windows),closed=len(closed)))
        all_rows.extend(closed)
        print(region,cell,"transitions",len(closed),flush=True)
    label="point_" if region=="au" and au_frame=="point" else ""
    save(DOC/f"bird_first_{region}_grid_landscape_{label}{start_rank}.json",dict(
        ranking_frame=au_frame if region=="au" else "point",summary=summary,transitions=all_rows,tiles=metadata))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("region",choices=["au","tw","us"])
    p.add_argument("--start",type=int,default=1);p.add_argument("--number",type=int,default=2)
    p.add_argument("--cache",type=Path,default=Path("../birdfirst"))
    p.add_argument("--tiles",type=Path,default=Path("../birdfirst"))
    p.add_argument("--au-frame",choices=["area","point"],default="area")
    a=p.parse_args();scan(a.cache,a.tiles,a.region,a.start,a.number,a.au_frame)
