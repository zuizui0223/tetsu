"""Recount species intersections from visits and audit support for actual within-grid controls."""
import argparse
import hashlib
import itertools
from collections import Counter
from datetime import date
from pathlib import Path

import numpy as np
import pandas as pd
from pyproj import Geod, Transformer

from analyze_hwi_directional_sites import cover_class, transects
from bird_first_direction import DOC, groups_and_aliases, save, visit_frame
from compare_hwi_stoc_seasons import summarize
from hwi_directional_sources import sample_cover,sha
from summarize_hwi_transfer import matching_controls
import json


def verify_region(cache,region,groups):
    data=json.loads((DOC/f"bird_first_{region}_directions.json").read_bytes())
    land=json.loads((DOC/f"bird_first_{region}_landscape.json").read_bytes())
    raw, designs=visit_frame(cache,region)
    status=Counter()
    for row in data["rows"]:
        frame=dict(designs)[row["design"]].set_index("eventID")
        f=frame.loc[row["events"]]
        assert len(f)==3 and f.index.is_unique and f.observer.nunique()==f.protocol.nunique()==f.year.nunique()==1
        assert tuple(f.date)==tuple(row["dates"])
        assert (pd.to_datetime(f.date).max()-pd.to_datetime(f.date).min()).days<=7
        _,_,dist=Geod(ellps="WGS84").inv(np.repeat(f.lon.iloc[0],2),np.repeat(f.lat.iloc[0],2),f.lon.iloc[1:],f.lat.iloc[1:])
        np.testing.assert_allclose(row["distance_m"],dist,rtol=.003,atol=1)
        assert max(row["distance_m"])/min(row["distance_m"])<=1.251
        assert np.max(np.abs(np.subtract(*row["cover"][1:])))<=.25
        for typ in ("shared_union","exact_name_shared_union"):
            lists=[{(data["taxa"][sp]["avonet"] if typ=="shared_union" else sp) for sp in species} for species in f.species]
            counts=[]
            for group in groups:
                a,b,c=[v & group for v in lists]
                counts.append([[len(a&v),len(a|v)] for v in (b,c)])
            assert row[typ]==counts
        status[row["status"]]+=1
        if "difference" in row:
            calc=[a/b-c/d for ((a,b),(c,d)) in row["shared_union"]]
            np.testing.assert_allclose([*calc,calc[0]-calc[1]],[row["low"],row["high"],row["difference"]])
    rows=[v for v in data["rows"] if "difference" in v]
    estimates={}
    for st,prot in sorted({(v["status"],v["protocol"]) for v in rows}):
        f=pd.DataFrame([dict(v,cell=tuple(v["cell"])) for v in rows if v["status"]==st and v["protocol"]==prot])
        estimates[st+" / "+prot]=summarize(f,["low","high","difference"])
    controls=Counter()
    for a,b in itertools.combinations(rows,2):
        if a["design"]==b["design"] and a["protocol"]==b["protocol"] and a["status"]!=b["status"] and matching_controls(a,b):
            controls[" / ".join(sorted([a["status"],b["status"]]))]+=1
    presence={}
    for win in land["windows"]:
        presence.setdefault((*win["cell"],win["year"]),set()).add(win["status"])
    for line in data["counts"]:
        for year in line["active_years"]:presence.setdefault((*line["cell"],year),set()).add("active")
    local_three=[k for k,v in presence.items() if {"active","open_former","closed_former"}<=v]
    screen=[]
    for p in sorted(DOC.glob(f"bird_first_{region}_grid_landscape_*.json")):
        g=json.loads(p.read_bytes());screen.extend(g["summary"])
        for v in g["transitions"]:presence.setdefault((*v["cell"],v["year"]),set()).add("closed_former")
    broader=[k for k,v in presence.items() if {"active","open_former","closed_former"}<=v]
    return dict(visits=len(raw),positions=len(raw[["lon","lat"]].drop_duplicates()),cells=len(data["counts"]),
                teams_or_effort={d:len(f) for d,f in designs},
                near_visits=sum(sum(c.values()) for grid in data["counts"] for c in grid["near"].values()),
                selected_triplets=status,estimated=estimates,matched_status_pairs=controls,
                windows=Counter(v["status"] for v in land["windows"]),
                three_statuses_near_visits=local_three,whole_cell_screen=screen,
                three_statuses_in_cell=broader)


def jiji(cache,tiles):
    _,blocks,_=pd.read_pickle(cache/"tw_geometry.pkl")
    data=json.loads((DOC/"bird_first_tw_directions.json").read_bytes())
    matched=[v for v in data["rows"] if v["route"]=="集集線"]
    assert len(matched)==3
    _,_,f,src,epsg,cand=next(b for b in blocks if any(r["route"]=="集集線" for r in b[-1]))
    by_id=f.set_index("eventID")
    coords=[[tuple(p) for p in by_id.loc[r["events"],["lon","lat"]].values] for r in matched]
    assert coords[0]==coords[1]==coords[2]
    assert len(set(by_id.loc[[e for r in matched for e in r["events"]],"observer"]))==1
    r=next(r for r in cand if r["route"]=="集集線")
    inv=Transformer.from_crs(epsg,4326,always_xy=True)
    cuts=[[tuple(round(v,7) for v in inv.transform(*xy)) for xy in cs] for cs in transects(r,src[0][r["k"]])]
    vals,_=sample_cover({(y,*p) for c in cuts for p in c for y in range(2017,2023)},tiles,geographic=True)
    rows=[]
    for row in sorted(matched,key=lambda v:v["year"]):
        _,c=cover_class(cuts,vals,row["year"])
        rows.append(dict(year=row["year"],day=row["dates"][0],status=row["status"],distance_m=row["distance_m"],
                         shared_union=row["shared_union"],low=row["low"],high=row["high"],difference=row["difference"],corridor=c))
    later=matched[-1]
    assert later["year"]==2022
    between=[]
    for pre in matched[:-1]:
        gap=abs((date.fromisoformat(pre["dates"][0]).replace(year=2022)-date.fromisoformat(later["dates"][0])).days)
        cover=float(np.max(np.abs(np.array(pre["cover"])-np.array(later["cover"]))))
        between.append(dict(pre_year=pre["year"],post_year=2022,calendar_day_gap=gap,
                            largest_cover_fraction_gap=cover,matched=bool(gap<=7 and cover<=.25)))
    return dict(same_sites_and_team=True,rows=rows,between_year_eligibility=between)


def verify_sources(cache):
    for name,source in json.loads((DOC/"bird_first_inputs.json").read_bytes()).items():
        path=cache/name
        if path.is_file():
            assert path.stat().st_size==source["bytes"] and sha(path)==source["sha256"], name
        else:
            assert len(json.loads((path/"ids.json").read_bytes()))==source["features"], name
            digest=hashlib.sha256()
            for p in sorted(path.glob("*.json")):
                digest.update(p.name.encode()+b"\0"+p.read_bytes())
            assert digest.hexdigest()==source["sha256"], name


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--cache",type=Path,default=Path("../birdfirst"))
    p.add_argument("--tiles",type=Path,default=Path("../directional_hwi"));p.add_argument("--avonet",type=Path,default=Path("../bbs_replication/avonet_official.xlsx"))
    a=p.parse_args();groups,_=groups_and_aliases(a.avonet)
    verify_sources(a.cache)
    result={reg:verify_region(a.cache,reg,groups) for reg in ("tw","au","us")}
    result["jiji"]=jiji(a.cache,a.tiles)
    fed=json.loads((DOC/"bird_first_us_federal.json").read_bytes())["rows"]
    result["federal_centerline_check"]=dict(selected=len(fed),
        computable=sum("difference" in v for v in fed),passes_state_assignment=sum(v["passes_state_active_assignment"] for v in fed))
    save(DOC/"bird_first_verified.json",result)
    print("Verified all stored numerators, denominators, matched dates, effort and distances.")
