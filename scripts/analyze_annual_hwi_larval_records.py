"""Relate multi-year HWI sharing to independently staged GBIF larval records."""
import argparse
import json
from pathlib import Path
from zipfile import ZipFile
import numpy as np
from analyze_seasonal_rail_resources import load_frame, larval_cells, safe_fit, ACTIVE, INACTIVE


def main(args):
    frame,fields=load_frame(args.frame)
    cells={tuple(r[k]) for r in frame for k in ("a","b")}
    prey=larval_cells(args.directory,cells)
    with ZipFile(args.frame) as z:
        all_years=json.loads(z.read(z.namelist()[0]))["years"]
    annual={(tuple(r["a"]),tuple(r["b"]),int(year)):r for year,rr in all_years.items() for r in rr}
    eligible=[]
    for r in frame:
        a,b=tuple(r["a"]),tuple(r["b"])
        if not all((c,s) in prey for c in (a,b) for s in (0,2)):
            continue
        row=r.copy()
        for f in fields+["difference_jaccard"]:
            row[f]=np.mean([annual[a,b,y][f] for y in (2023,2024,2025)])
        # The archived response uses high minus low HWI.
        row["difference_jaccard"] *= -1
        for s,label in ((0,"spring"),(2,"autumn")):
            counts=[prey[c,s] for c in (a,b)]
            row[label]=min(n/tot for n,tot in counts)
            effort=np.log1p([tot for _,tot in counts])
            row[label+"_count_mean"]=effort.mean()
            row[label+"_count_gap"]=abs(effort[1]-effort[0])
        eligible.append(row)
    result={"candidate_boundaries":len(frame),"held_spring_and_autumn_support":len(eligible)}
    controls=fields+[s+k for s in ("spring","autumn") for k in ("_count_mean","_count_gap")]
    qs={s:np.quantile([r[s] for r in eligible],[.25,.75]).tolist() for s in ("spring","autumn")}
    result["quartiles"]=qs
    result["rail_before_adding_larvae"]=safe_fit(eligible,controls,"difference_jaccard",{ACTIVE:1,INACTIVE:-1})
    joint=controls+["spring","autumn"]
    result["rail_after_adding_larvae"]=safe_fit(eligible,joint,"difference_jaccard",{ACTIVE:1,INACTIVE:-1})
    for s in ("spring","autumn"):
        result[s+"_per_iqr"]=safe_fit(eligible,joint,"difference_jaccard",{s:qs[s][1]-qs[s][0]})
    # The annual comparison admits tropical boundaries without assigning local seasons.
    annual_rows=[]
    for r in all_years["2023"]:
        a,b=tuple(r["a"]),tuple(r["b"])
        totals=[]
        for c in (a,b):
            totals.append([json.loads((args.directory/f"{c[0]}_{c[1]}_{stage}.json").read_bytes())["total"]
                           for stage in ("larvae","all")])
        if any(total<20 for larvae,total in totals):
            continue
        assert all(0<=larvae<=total for larvae,total in totals)
        row=r.copy()
        for f in fields+["difference_jaccard"]:
            row[f]=np.mean([annual[a,b,y][f] for y in (2023,2024,2025)])
        row["difference_jaccard"]*=-1
        v=np.log1p([n for k,n in totals])
        row.update(larvae=min(k/n for k,n in totals), lep_mean=v.mean(),lep_gap=abs(v[0]-v[1]))
        annual_rows.append(row)
    q=np.quantile([r["larvae"] for r in annual_rows],[.25,.75])
    controls=fields+["lep_mean","lep_gap"]
    result["all_latitudes_annual"]={"quartiles":q.tolist(),
        "rail_before":safe_fit(annual_rows,controls,"difference_jaccard",{ACTIVE:1,INACTIVE:-1}),
        "rail_after":safe_fit(annual_rows,controls+["larvae"],"difference_jaccard",{ACTIVE:1,INACTIVE:-1}),
        "larvae_per_iqr":safe_fit(annual_rows,controls,"difference_jaccard",{"larvae":float(q[1]-q[0])})}
    # Difference in resource slopes associated with active vs inactive crossings.
    for r in annual_rows:
        centered=(r["larvae"]-np.mean(q))/(q[1]-q[0])
        r["larvae_active"]=centered*r[ACTIVE]
        r["larvae_inactive"]=centered*r[INACTIVE]
    result["all_latitudes_annual"]["rail_by_larvae_per_iqr"]=safe_fit(
        annual_rows,controls+["larvae"],"difference_jaccard",{"larvae_active":1,"larvae_inactive":-1})
    result["annual_leave_continent_out"]={}
    for continent in sorted({r["continent"] for r in annual_rows}):
        subset=[r for r in annual_rows if r["continent"]!=continent]
        result["annual_leave_continent_out"][continent]=safe_fit(subset,controls,"difference_jaccard",{"larvae":float(q[1]-q[0])})
    args.out.write_text(json.dumps(result,indent=2),encoding="utf8")


if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("frame","directory","out"):
        p.add_argument(k,type=Path)
    main(p.parse_args())
