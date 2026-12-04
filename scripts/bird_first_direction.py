"""Screen survey-first grids and construct matched directional assemblage contrasts."""
import argparse
import json
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from pyproj import Transformer
from shapely import STRtree, box, points
from shapely.geometry import Point

from analyze_hwi_directional_sites import cover_class, transects
from check_hwi_transfer import measure, sample, taxa_sets
from hwi_directional_geometry import geometry_pairs
from hwi_directional_sources import GRID, sample_cover
from hwi_transfer_frames import project_sites, track_index

DOC = Path(__file__).resolve().parents[1]/"docs"/"railway_edges"


def json_default(v):
    if isinstance(v, np.generic):
        return v.item()
    raise TypeError(type(v))


def save(file, obj):
    file.write_text(json.dumps(obj, default=json_default, ensure_ascii=False, indent=2)+"\n", encoding="utf8")


def subset(index, area, epsg):
    ways, tree = index
    return track_index([ways[i] for i in sorted(tree.query(area))], epsg)


def status_at(point, status, source):
    return {source[1][i][1] for i in source[2].query(point,predicate="dwithin",distance=40)} == {status}


def consistent(cuts, status, src, after):
    return bool(cuts) and all(status_at(Point(c[0]),status,src) and
                              (after is src or status_at(Point(c[0]),status,after)) for c in cuts)


def dated_route(r,src,after,region,epsg):
    cuts = transects(r,src[0][r["k"]])
    if consistent(cuts,r["status"],src,after):
        return True
    if region != "tw" or r["route"] != "集集線" or not cuts:
        return False
    inv = Transformer.from_crs(epsg,4326,always_xy=True)
    for c in cuts:
        lon,lat = inv.transform(*c[0])
        p = Point(c[0])
        following = {after[1][k][0] for k in after[2].query(p,predicate="dwithin",distance=40)}
        if not (120.786 < lon < 120.855 and 23.80 < lat < 23.85 and
                following == {"集集線 (暫停營運)"} and status_at(p,"active",src)):
            return False
    # Ministry of Transportation documents replacement buses from 26 August 2021.
    # All surveys here were in the first round in March-June of the given year.
    r["status"] = "active" if r["year"] <= 2021 else "temporary_suspension"
    return True


def visit_frame(cache, region):
    raw = pd.read_pickle(cache/(region+"_events.pkl"))
    if region in ("tw","us"):
        complete = raw[raw.complete & raw.observer.ne("")].copy()
        return raw, [("same_team",complete)]
    valid = raw[raw.complete].copy()
    named = ~valid.observer.fillna("").str.fullmatch(
        r"\s*|Birds Australia|BirdLife Australia|anonymous|unknown",case=False)
    identified = valid[named | valid.recorder_id.fillna("").ne("")].copy()
    identified["observer"] = identified.recorder_id.where(identified.recorder_id.ne(""),identified.observer)
    # Size, time and area are matched in this second design. Observer identity is unpublished.
    single = valid[valid.effort.eq("1 observer(s)")].copy()
    single["observer"] = "one observer, identity unavailable"
    return raw, [("same_team",identified),("single_observer_effort",single)]


def make_indices(cache, region):
    keys = ["tw20","tw23"] if region == "tw" else (["us_reference","us_earlier"] if region=="us" else ["au"])
    indexes = []
    for k in keys:
        ways = pd.read_pickle(cache/(k+"_tracks.pkl"))
        indexes.append((ways,STRtree([g for _,_,g in ways])))
    return indexes


def candidate_windows(frame, src, after, cell, epsg):
    # Consider one visit-adjacent window per half-kilometre of the mapped former line and year.
    # Windows can overlap after clipping near a track end. They count support, not independent replicates.
    inv = Transformer.from_crs(epsg,4326,always_xy=True)
    windows = {}
    unique = frame.drop_duplicates(["x","y","year"])
    for r in unique.itertuples():
        p = Point(r.x,r.y)
        hits = src[2].query(p,predicate="dwithin",distance=1000)
        former = [k for k in hits if src[1][k][1] == "former" and src[0][k].length >= 500]
        for k in former:
            line = src[0][k]
            station = line.project(p)
            start = min(500*int(station//500),line.length-500)
            key = (int(k),round(start,2),int(r.year))
            if key in windows:
                continue
            cuts = transects(dict(lo=start,hi=start+500),line)
            # Enforce the actual grid at both ends of the window and the bird visit.
            endpoints = [inv.transform(*line.interpolate(d).coords[0]) for d in (start,start+500)]
            if any(tuple(int((a+b)//200000) for a,b in zip(GRID.transform(*xy),(17400000,7400000))) != tuple(cell)
                   for xy in endpoints) or not consistent(cuts,"former",src,after):
                continue
            cuts = [[tuple(round(x,7) for x in inv.transform(*p)) for p in cut] for cut in cuts]
            windows[key] = dict(cell=cell,year=r.year,route=src[1][k][0],cuts=cuts)
    return list(windows.values())


def groups_and_aliases(path):
    groups = taxa_sets(path)
    exact = set.union(*groups)
    maps = defaultdict(set)
    for sheet, col in (("BirdLife-eBird crosswalk","Species2"),("BirdLife–BirdTree crosswalk","Species3")):
        cross = pd.read_excel(path,sheet_name=sheet,usecols=["Species1",col]).dropna().drop_duplicates()
        for alias, canonical in zip(cross[col],cross.Species1):
            maps[alias].add(canonical)
    aliases = {name:next(iter(to)) for name,to in maps.items() if len(to)==1 and name not in exact and next(iter(to)) in exact}
    return groups, aliases


def generate(cache, region):
    raw, designs = visit_frame(cache,region)
    indexes = make_indices(cache,region)
    all_visits = project_sites(raw,4326)
    blocks = []
    counts = []
    windows = []
    for cell, f in all_visits.groupby("cell"):
        lon = f.lon.mean()
        epsg = (32600 if region in ("tw","us") else 32700) + int((lon+180)//6)+1
        area = box(f.lon.min()-.025,f.lat.min()-.025,f.lon.max()+.025,f.lat.max()+.025)
        src = subset(indexes[0],area,epsg)
        after = subset(indexes[1],area,epsg) if len(indexes)>1 else src
        f = project_sites(f,epsg)
        count = dict(cell=cell,visits=len(f),positions=len(f[["lon","lat"]].drop_duplicates()),near={},active_years=[])
        counts.append(count)
        if not src[0]:
            continue
        for yr, year in f.groupby("year"):
            nearids,dist = src[2].query_nearest(points(year.x,year.y),return_distance=True,all_matches=False)
            c = Counter(src[1][k][1] for k in nearids[1][dist<=1000])
            count["near"][int(yr)] = c
            # Independent support for a surface active alignment in this cell and year.
            for j,k in zip(*nearids[:,dist<=1000]):
                if src[1][k][1]!="active":
                    continue
                r=year.iloc[j]
                center=src[0][k].interpolate(src[0][k].project(Point(r.x,r.y)))
                gx,gy=GRID.transform(*Transformer.from_crs(epsg,4326,always_xy=True).transform(center.x,center.y))
                if (int((gx+17400000)//200000),int((gy+7400000)//200000))==tuple(cell) and status_at(center,"active",after):
                    count["active_years"].append(int(yr))
                    break
        windows.extend(candidate_windows(f,src,after,cell,epsg))
        for name, data in designs:
            selected = data[data.eventID.isin(f.eventID)]
            for protocol, samples in selected.groupby("protocol"):
                sites = project_sites(samples,epsg)
                cand, n = geometry_pairs(sites,src,src)
                raw_num = Counter(r["status"] for r in cand)
                cand = [r for r in cand if dated_route(r,src,after,region,epsg)]
                count.setdefault("designs",[]).append(dict(name=name,protocol=protocol,eligible=len(sites),
                        unambiguous=n,geometry=raw_num,dated_geometry=Counter(r["status"] for r in cand)))
                if cand:
                    blocks.append((name,protocol,sites,src,epsg,cand))
        print(region,cell,"visits",len(f),"windows so far",len(windows),flush=True)
    pd.to_pickle((counts,blocks,windows),cache/(region+"_geometry.pkl"))


def evaluate(cache, tiles, avonet, region):
    counts,blocks,windows = pd.read_pickle(cache/(region+"_geometry.pkl"))
    groups,aliases = groups_and_aliases(avonet)
    if region == "tw":
        # Taiwan checklist locality resolves the Spotted Dove split. Both names
        # are retained in the taxon ledger and literal-name counts remain available.
        aliases.update({"Streptopelia chinensis":"Spilopelia chinensis",
                        "Copsychus malabaricus":"Kittacincla malabarica"})
    allowed = set.union(*groups)
    rows=[]; selection=Counter(); etags={}; used_names=Counter();tax_names={}
    for name,protocol,sites,src,epsg,cand in blocks:
        matched,funnel,meta=sample(cand,sites,src,epsg,tiles)
        etags.update(meta)
        selection.update({f"{name}/{protocol}/{k}":v for k,v in funnel.items()})
        original=measure(matched,sites,groups)
        corrected=sites.copy()
        corrected["species"]=[[aliases.get(sp,sp) for sp in seen] for seen in sites.species]
        by_id=sites.set_index("eventID")
        for row,raw in zip(measure(matched,corrected,groups),original):
            row.update(design=name,protocol=protocol,exact_name_shared_union=raw["shared_union"])
            assert row["events"]==raw["events"]
            for ev in row["events"]:
                used_names.update(by_id.loc[ev,"species"])
            rows.append(row)
    for sp,n in sorted(used_names.items()):
        tax_names[sp]={"detections":n,"avonet":aliases.get(sp,sp) if aliases.get(sp,sp) in allowed else None}
    target=DOC/("bird_first_"+region+"_directions.json")
    save(target,dict(counts=counts,selection=selection,tiles=etags,taxa=tax_names,rows=rows))
    print(region, "directional",len(rows),selection,flush=True)


def landscape(cache,tiles,region):
    counts,_,windows = pd.read_pickle(cache/(region+"_geometry.pkl"))
    requests = {(y,*p) for w in windows for cut in w["cuts"] for p in cut
                for y in (2017,2018,w["year"]-1,w["year"])}
    print(region, len(windows),"windows",len(requests),"samples",flush=True)
    vals,metadata=sample_cover(requests,tiles,geographic=True) if requests else ({},{})
    rows=[]
    for w in windows:
        label,diag=cover_class(w["cuts"],vals,w["year"])
        rows.append(dict(cell=w["cell"],year=w["year"],route=w["route"],center=w["cuts"][2][0],status=label,**diag))
    save(DOC/("bird_first_"+region+"_landscape.json"),dict(tiles=metadata,windows=rows))
    print(region,"landscape",Counter(r["status"] for r in rows),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage",choices=["generate","evaluate","landscape"]);p.add_argument("region",choices=["tw","au","us"])
    p.add_argument("--cache",type=Path,default=Path("../birdfirst"))
    p.add_argument("--tiles",type=Path,default=Path("../directional_hwi"))
    p.add_argument("--avonet",type=Path,default=Path("../bbs_replication/avonet_official.xlsx"))
    a=p.parse_args()
    if a.stage=="generate": generate(a.cache,a.region)
    elif a.stage=="evaluate": evaluate(a.cache,a.tiles,a.avonet,a.region)
    else: landscape(a.cache,a.tiles,a.region)
