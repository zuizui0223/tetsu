"""Match actual field visits to directions and report the stage at which comparisons stop."""
import argparse
import json
import math
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
import shapely
from pyproj import Transformer
from shapely.geometry import shape

from analyze_hwi_directional_sites import DOCS, VALID, cover_class, habitat_grid, transects
from hwi_directional_geometry import geometry_pairs, agrees, lines
from shapely.geometry import Point
from hwi_directional_sources import sample_cover, sha
from hwi_transfer_frames import (australian_visits,europe_visits,fin_tracks,france_visits,nz_tracks,
                                 nz_visits,project_sites,track_index)
from verify_post_canopy_cover import observation_year


def taxa_sets(avonet):
    if sha(avonet)!="eb645e83dddb40f1654a3e8d721998dbca76eff540231b7b809267c1e96f8d3e":
        raise ValueError("Unexpected AVONET edition")
    d=pd.read_excel(avonet,sheet_name="AVONET1_BirdLife",usecols=["Species1","Hand-Wing.Index"]).dropna()
    return [set(d.loc[mask,"Species1"]) for mask in (d["Hand-Wing.Index"]<21,d["Hand-Wing.Index"]>=21)]


def sample(candidates,sites,source,epsg,cache):
    inv=Transformer.from_crs(epsg,4326,always_xy=True)
    def coords(points):return [tuple(round(x,7) for x in inv.transform(*p)) for p in points]
    habitats={};dates=set();out=[];funnel=Counter()
    for r in candidates:
        for idx in (r["i"],r["j"],r["q"]):
            habitats[idx]=coords(habitat_grid(sites.loc[idx]))
            dates.update((r["year"],*p) for p in habitats[idx])
        if r["status"]=="former" and r["year"]>=2020:
            r["cuts"]=[coords(cut) for cut in transects(r,source[0][r["k"]])]
            dates.update((y,*p) for cut in r["cuts"] for p in cut for y in (2017,2018,r["year"]-1,r["year"]))
    historical={v for v in dates if v[0]<2025}
    vals,tiles=sample_cover(historical,cache,geographic=True) if historical else ({},{})
    recent=sorted((x,y) for year,x,y in dates if year==2025)
    if recent: vals.update({(2025,*p):v for p,v in observation_year(recent).items()})
    for r in candidates:
        label=r["status"]
        if label=="former":
            if r["year"]<2020 or not r["cuts"]:label="former_baseline"
            else:label=cover_class(r["cuts"],vals,r["year"])[0]
        funnel["geometry_"+label]+=1
        fractions=[]
        for idx in (r["i"],r["j"],r["q"]):
            v=[vals[(r["year"],*p)] for p in habitats[idx]]
            v=np.array([x for x in v if x in VALID])
            if len(v)>=.8*len(habitats[idx]):
                fractions.append([np.mean(v==c) for c in (2,5,7)]+[np.mean(~np.isin(v,[2,5,7]))])
        if len(fractions)!=3: continue
        delta=np.abs(np.array(fractions[1])-fractions[2])
        if max(delta)>.25: continue
        r["label"]=label;r["cover"]=fractions
        r["score"]=abs(math.log(r["da"]/r["dc"]))/math.log(1.25)+r["offset_gap"]/250+float(delta.mean())/.25
        out.append(r);funnel["vegetation_"+label]+=1
    return out,dict(funnel),tiles


def measure(candidates,sites,groups):
    taken=set(); rows=[]
    for r in sorted(candidates,key=lambda v:(v["score"],v["i"],v["j"],v["q"])):
        ids=[r[k] for k in ("i","j","q")]
        keys={(r["year"],sites.loc[i,"lon"],sites.loc[i,"lat"]) for i in ids}
        if keys & taken: continue
        taken.update(keys)
        lists=[set(sites.at[i,"species"]) for i in ids]
        row=dict(status=r["label"],route=r["route"],year=int(r["year"]),cell=list(r["cell"]),
                 dates=[sites.at[i,"date"] for i in ids],events=[str(sites.at[i,"eventID"]) for i in ids],
                 distance_m=[round(r["da"],1),round(r["dc"],1)],cover=r["cover"])
        ds=[]
        for group in groups:
            a,b,c=[s&group for s in lists]
            counts=[[len(a&v),len(a|v)] for v in (b,c)]
            ds.append(counts)
        row["shared_union"]=ds
        if all(n for gg in ds for _,n in gg):
            diff=[z[0][0]/z[0][1]-z[1][0]/z[1][1] for z in ds]
            row.update(low=diff[0],high=diff[1],difference=diff[0]-diff[1])
        rows.append(row)
    return rows


def run(a):
    c=a.cache
    if a.program=="NZ":
        f,n=nz_visits(c/"nz5.zip");rails=nz_tracks(a.nz_routes);epsg=2193
    elif a.program.startswith("FR"):
        stoc=a.tiles.parent/"europe_atlas/stoc.zip"
        if sha(stoc)!="85ede3c89c94a6cda93b86517480d2b98fd8eb796f5e8b9f881993b62023bbf4":
            raise ValueError("Unexpected STOC archive edition")
        f,n=france_visits(stoc,early=a.program=="FR_early");epsg=2154
        src=lines(a.tiles/"sncf_2018.geojson",True)
        after_path=a.tiles.parent/"fr_rail_history/old.json"
        if sha(after_path)!="a4132c9b58d47f7f50a8d6684d18c0d50ff6b3f97b8bfddf7a11ed0614ab873b":
            raise ValueError("Unexpected follow-up rail snapshot")
        after=lines(after_path,False)
    elif a.program=="FI":
        f,n=europe_visits(c/"fin_species.zip");rails,original=fin_tracks(c);epsg=3067
    else:
        f,n=australian_visits(c);epsg=32756
        rails=[(name,status,shape(json.loads((c/(name+".geojson")).read_bytes())["geometry"]))
               for name,status in (("AU_nsw","former"),("AU_casino_kyogle","active"),("AU_byron","active"))]
    f=project_sites(f,epsg)
    if not a.program.startswith("FR"):
        src=track_index(rails,epsg)
        after=src
    distances=src[2].query_nearest(shapely.points(f.x,f.y),return_distance=True,all_matches=False)
    near=f.iloc[distances[0][0][distances[1]<=1000]].copy()
    counts=dict(source_occurrences=n,visits=len(f),positions=len(f[["lon","lat"]].drop_duplicates()),
                within_1km=len(near),within_1km_positions=len(near[["lon","lat"]].drop_duplicates()),
                tracks=len(src[0]),within_1km_by_route=Counter(src[1][idx][0] for idx in distances[0][1][distances[1]<=1000])
                if a.program in ("AU","NZ") else {})
    counts["minimum_track_distance_m"]=round(float(np.min(distances[1])),1)
    if a.program=="FI":
        broad,_=geometry_pairs(near,src,after)
        counts["geometry_including_withheld_lists"]=dict(Counter(r["status"] for r in broad))
        near=near[near.complete].copy()
    if a.program=="AU":
        counts["protocols_near"]=near.protocol.value_counts().to_dict()
        survey_arm=Counter()
        for j,k in zip(*distances[0][:,distances[1]<=1000]):
            event=f.iloc[j]
            if event["year"] in (2024,2025):
                survey_arm[(src[1][k][0],tuple(event["cell"]),event["protocol"])]+=1
        counts["post_by_track_grid_protocol"]=[dict(route=k[0],cell=k[1],protocol=k[2],visits=v)
                                               for k,v in sorted(survey_arm.items())]
        near=near[near.protocol.str.contains(r"2\s*ha.*20\s*min",case=False,na=False)].copy()
    if a.program=="NZ":
        counts["observer_is_agency_only"]=sorted(near.observer.dropna().unique().tolist())
    # Agency-labelled observations can bound available geometry, but cannot be used as same-observer visits.
    counts["fixed_effort_near"]=len(near)
    near=near[near.observer.notna()].copy()
    if len(near):
        cand,n_geom=geometry_pairs(near,src,after)
    else:cand,n_geom=[],0
    counts["geometry_and_dates"]=len(cand)
    counts["near_unambiguous_track"]=n_geom
    counts["geometry_status"]=dict(Counter(r["status"] for r in cand))
    print(a.program,"geometry",counts["geometry_status"],flush=True)
    if a.program.startswith("FR"):
        cand=[r for r in cand if all(agrees(Point(cut[0]),src[1][r["k"]],after)
                                  for cut in transects(r,src[0][r["k"]]))]
    if a.program=="NZ": cand=[r for r in cand if near.at[r["i"],"observer"]!="New Zealand Department of Conservation"]
    matched,funnel,tiles=sample(cand,near,src,epsg,a.tiles)
    if a.program.startswith("FR"):
        for r in matched:
            if r["route"]=="890605" and r["label"]!="active":r["label"]="private_freight"
    rows=measure(matched,near,taxa_sets(a.avonet))
    if a.program=="FI" and rows:
        orig=track_index([(str(k),s,shapely.LineString(x)) for k,s,x in original],epsg)
        by_event=near.set_index("eventID")
        aliases={"Coloeus monedula":"Corvus monedula","Curruca communis":"Sylvia communis"}
        groups=taxa_sets(a.avonet)
        for row in rows:
            focus=by_event.loc[row["events"]]
            ways=set()
            for x,y in zip(focus.x,focus.y):
                k=orig[2].nearest(Point(x,y));ways.add(orig[1][k][0])
            row["map_ways"]=sorted(ways)
            corrected=[{aliases.get(sp,sp) for sp in seen} for seen in focus.species]
            counts_by_group=[]
            for group in groups:
                shared,along,across=[ls&group for ls in corrected]
                counts_by_group.append([[len(shared&other),len(shared|other)] for other in (along,across)])
            row["accepted_synonyms_shared_union"]=counts_by_group
    result=dict(program=a.program,counts=counts,selection=funnel,tiles=tiles,rows=rows)
    a.out.write_text(json.dumps(result,indent=2,default=lambda x:x.item())+"\n",encoding="utf8")
    print(a.program,counts,funnel,len(rows),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("program",choices=["AU","NZ","FI","FR","FR_early"])
    for k in ("cache","nz_routes","tiles","avonet","out"):p.add_argument("--"+k,type=Path,required=True)
    run(p.parse_args())
