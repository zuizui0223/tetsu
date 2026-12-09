"""Matched directional comparison of actual French breeding-bird point counts."""
import argparse
import gzip
import json
import math
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import t
from shapely.geometry import Point

from hwi_directional_geometry import agrees, geometry_pairs, lines, tangent
from hwi_directional_sources import fetch_rails, read_visits, sample_cover, sha

DOCS = Path(__file__).resolve().parents[1]/"docs"/"railway_edges"
LAND = {2,4,5,7,8,11}
VALID = LAND | {1,9}
OPEN = {5,8,11}


def transects(row,line):
    lo,hi=row["lo"],row["hi"]
    width=max(500.,hi-lo)
    if line.length<width:
        return []
    start=np.clip((lo+hi-width)/2,0,line.length-width)
    n=math.ceil(width/100)
    cuts=[]
    for pos in start+width*(np.arange(n)+0.5)/n:
        center=np.asarray(line.interpolate(pos).coords[0])
        dx,dy=tangent(line,pos)
        cuts.append([tuple(np.round(center+s*np.array([-dy,dx]),2)) for s in (0,-30,30)])
    return cuts


def habitat_grid(site):
    return [(round(site.x+dx,2),round(site.y+dy,2))
            for dx in (-200,-100,0,100,200) for dy in (-200,-100,0,100,200)
            if dx*dx+dy*dy<=200**2]


def cover_class(cuts,cover,year):
    stable=new_trees=recent_trees=valid=0
    for points in cuts:
        raw={y:[cover[(y,*p)] for p in points] for y in {2017,2018,year-1,year}}
        if any(raw[y][0] not in VALID for y in (2017,2018)) or any(
                c not in VALID for y in (year-1,year) for c in raw[y]):
            continue
        valid+=1
        recently_wooded=all(c==2 for y in (year-1,year) for c in raw[y])
        recent_trees+=int(recently_wooded)
        if all(raw[y][0] in OPEN for y in (2017,2018)):
            stable+=int(all(raw[y][0] in OPEN for y in (year-1,year)))
            new_trees+=int(recently_wooded)
    label="other_former"
    if valid>=0.8*len(cuts):
        if stable>=2*len(cuts)/3:
            label="open_former"
        elif new_trees>=2*len(cuts)/3:
            label="closed_former"
    return label,{"n":len(cuts),"valid":valid,"stable_open":stable,
                  "recent_trees":recent_trees,"open_to_trees":new_trees}


def geometric_support(sites,before,after,cache):
    candidates,near=geometry_pairs(sites,before,after)
    site_by_id={r.Index:r for r in sites.itertuples()}
    support=Counter()
    needed=set()
    eligible=[]
    habitats={}
    for r in candidates:
        cuts=transects(r,before[0][r["k"]])
        if not cuts or not all(agrees(Point(s[0]),before[1][r["k"]],after) for s in cuts):
            continue
        support[r["status"]]+=1
        r["cuts"]=cuts
        eligible.append(r)
        for h in (r["i"],r["j"],r["q"]):
            habitats[h]=habitat_grid(site_by_id[h])
            needed.update((r["year"],*p) for p in habitats[h])
        if r["status"]=="former":
            needed.update((y,*p) for y in {2017,2018,r["year"]-1,r["year"]} for s in cuts for p in s)
    print(f"Before reading outcomes: {len(eligible)} triples, {len(needed)} cover samples",flush=True)
    cover,metadata=sample_cover(needed,cache)
    fractions={}
    for h,points in habitats.items():
        vals=[cover[(site_by_id[h].year,*p)] for p in points]
        vals=np.array([v for v in vals if v in VALID])
        if len(vals)>=0.8*len(points):
            fractions[h]=np.array([np.mean(vals==c) for c in (2,5,7)]+[np.mean(~np.isin(vals,[2,5,7]))])
    classes=Counter()
    former_cover=[]
    matched=[]
    for r in eligible:
        if r["status"]=="former":
            label,audit=cover_class(r["cuts"],cover,r["year"])
            former_cover.append(dict(year=int(r["year"]),route=r["route"],classification=label,**audit))
        else:
            label="active"
        classes[label]+=1
        if not all(h in fractions for h in (r["i"],r["j"],r["q"])):
            continue
        diff=np.abs(fractions[r["j"]]-fractions[r["q"]])
        if max(diff)>0.25:
            continue
        r["class"]=label
        r["max_veg_gap"]=float(max(diff))
        r["score"]=abs(math.log(r["da"]/r["dc"]))/math.log(1.25)+r["offset_gap"]/250+diff.mean()/0.25
        matched.append(r)
    chosen=[]; used=set()
    for r in sorted(matched,key=lambda r:(r["score"],r["i"],r["j"],r["q"])):
        ids={r["i"],r["j"],r["q"]}
        if not ids & used:
            chosen.append(r);used.update(ids)
    return chosen,dict(point_years=len(sites),points_near_stable_rail=near,
                       angle_distance_effort_candidates=len(candidates),
                       along_entire_reach=dict(support),canopy_class_before_vegetation=dict(classes),
                       after_vegetation=dict(Counter(r["class"] for r in matched)),
                       disjoint=dict(Counter(r["class"] for r in chosen)),
                       former_candidate_cover=former_cover),metadata


def estimates(series):
    n=len(series)
    if n==0:
        return {"n_cells":0,"estimate":None,"interval95":None}
    mean=float(series.mean())
    half=float(t.ppf(.975,n-1)*series.std(ddof=1)/math.sqrt(n)) if n>=5 else None
    return {"n_cells":n,"estimate":mean,"interval95":[mean-half,mean+half] if half is not None else None}


OUTCOMES=["along_low","across_low","along_high","across_high","low","high","difference"]


def mean_cells(rows):
    if rows.empty:
        return pd.DataFrame(columns=OUTCOMES,dtype=float)
    return (rows.groupby(["cell","route","year"])[OUTCOMES].mean()
            .groupby(["cell","route"]).mean().groupby("cell").mean())


def run(args):
    sites=read_visits(args.stoc,args.cache)
    fetch_rails(args.before,args.after)
    if sha(args.avonet)!="eb645e83dddb40f1654a3e8d721998dbca76eff540231b7b809267c1e96f8d3e":
        raise ValueError("AVONET workbook differs from the pinned edition")
    b=lines(args.before,True);a=lines(args.after,False)
    chosen,support,tiles=geometric_support(sites,b,a,args.cache)
    traits=pd.read_excel(args.avonet,sheet_name="AVONET1_BirdLife",usecols=["Species1","Hand-Wing.Index"]).dropna()
    if traits.Species1.duplicated().any():
        raise ValueError("Duplicate AVONET species")
    sets=[set(traits.loc[cond,"Species1"]) for cond in (traits["Hand-Wing.Index"]<21,traits["Hand-Wing.Index"]>=21)]
    panel=json.loads(gzip.decompress((DOCS/"bbs_landscape_frame.json.gz").read_bytes()))
    old_cells={tuple(c) for row in panel["rows"] for c in row["edge"]}
    raw=set();rows=[]
    for r in chosen:
        lists=[set(sites.at[r[k],"species"]) for k in ("i","j","q")]
        raw.update(set.union(*lists));rr={k:r[k] for k in ("cell","route","year","class","da","dc","offset_gap","max_veg_gap")}
        rr["old_cell"]=rr["cell"] in old_cells
        rr["mapped_class"]=rr["class"]
        # Sale by SNCF did not terminate operations on this industrial feeder.
        # Keep its mapped result inspectable, outside the active-RFN / former groups.
        if rr["route"]=="890605" and rr["class"]!="active":
            rr["class"]="private_freight"
        for label,guild in zip(("low","high"),sets):
            focal,along,across=[s & guild for s in lists]
            for direction,other in [("along",along),("across",across)]:
                union=focal|other
                rr[direction+"_"+label]=len(focal&other)/len(union) if union else None
                rr[direction+"_"+label+"_counts"]=[len(focal&other),len(union)]
        rows.append(rr)
    table=pd.DataFrame(rows,columns=["cell","route","year","class","mapped_class","da","dc","offset_gap","max_veg_gap","old_cell",
                                   *OUTCOMES[:4],*[k+"_counts" for k in OUTCOMES[:4]]])
    table=table.dropna(subset=OUTCOMES[:4]).copy()
    for label in ("low","high"):
        table[label]=table["along_"+label]-table["across_"+label]
    table["difference"]=table.low-table.high
    groups={}; cells={}
    for label in ("active","open_former","closed_former","other_former","private_freight",
                  "active_including_private","mapped_open_before_history_check"):
        if label=="mapped_open_before_history_check":
            mask=table.mapped_class=="open_former"
        elif label=="active_including_private":
            mask=table["class"].isin(["active","private_freight"])
        else:
            mask=table["class"]==label
        sub=table.loc[mask]
        cell=mean_cells(sub);cells[label]=cell
        groups[label]={"n_triples":len(sub),"n_routes":sub.route.nunique(),
                       "years":dict(Counter(map(str,sub.year))),"old_panel_cells":sub.loc[sub.old_cell==True,"cell"].nunique(),
                       "distance_m": {k:float(sub[k].mean()) for k in ("da","dc","offset_gap","max_veg_gap")} if len(sub) else {},
                       **{k:estimates(cell[k]) for k in OUTCOMES}}
    interactions={}
    for left,right in [("active","open_former"),("active","closed_former"),("open_former","closed_former")]:
        diff=(cells[left].difference-cells[right].difference).dropna()
        interactions[left+"_minus_"+right]=estimates(diff)
    report={"years":[2020,2021],"sources_sha256":{k:sha(getattr(args,k)) for k in ("stoc","avonet","before","after")},
            "annual_cover_etag":tiles,"support":support,"matched_species_names":len(raw & set.union(*sets)),
            "observed_species_names":len(raw),"unmatched_species":sorted(raw-set.union(*sets)),
            "groups":groups,"between_classes_same_cells":interactions,
            "triples":table.assign(cell=table.cell.map(lambda c:list(map(int,c)))).to_dict("records")}
    args.out.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n",encoding="utf8")
    print({k:v for k,v in support.items() if k!="former_candidate_cover"},flush=True)
    for k,v in groups.items():
        print(k,v["n_triples"],v["difference"],flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for flag in ("stoc","avonet","before","after","cache","out"):
        p.add_argument("--"+flag,required=True,type=Path)
    run(p.parse_args())
