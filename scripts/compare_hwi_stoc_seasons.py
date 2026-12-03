"""Compare both visits to identical, originally matched directional triplets."""
import argparse
import json
from pathlib import Path

import pandas as pd
from scipy.stats import t

from analyze_hwi_directional_sites import geometric_support
from check_hwi_transfer import taxa_sets
from hwi_directional_geometry import lines
from hwi_directional_sources import read_visits
from hwi_transfer_frames import france_visits


def outcome(lists,groups):
    counts=[]
    for group in groups:
        a,b,c=[s&group for s in lists]
        counts.append([[len(a&v),len(a|v)] for v in (b,c)])
    return counts


def difference(counts):
    if any(b==0 for group in counts for _,b in group):return None
    lo,hi=[c[0][0]/c[0][1]-c[1][0]/c[1][1] for c in counts]
    return lo-hi


def summarize(frame,cols):
    cells=(frame.groupby(["cell","route","year"])[cols].mean()
           .groupby(["cell","route"]).mean().groupby("cell").mean())
    out={}
    for k in cols:
        v=cells[k];mean=float(v.mean())
        half=float(t.ppf(.975,len(v)-1)*v.sem()) if len(v)>=5 else None
        out[k]=dict(estimate=mean,interval=[mean-half,mean+half] if half is not None else None)
    return dict(n_rows=len(frame),n_routes=frame.route.nunique(),n_cells=len(cells),estimates=out)


def main(a):
    sites=read_visits(a.stoc,a.cache)
    chosen,_,_=geometric_support(sites,lines(a.before,True),lines(a.after,False),a.cache)
    groups=taxa_sets(a.avonet)
    per_season={}
    for early,key in [(True,"early"),(False,"late")]:
        frame,_=france_visits(a.stoc,early=early)
        frame["doy"]=pd.to_datetime(frame.date).dt.dayofyear
        per_season[key]=frame.set_index(["lon","lat","observer","year","doy"]).species.to_dict()
    rows=[]
    for r in chosen:
        if r["class"] not in ("active","open_former") or r["route"]=="890605":continue
        parts={"early":[],"late":[],"pooled":[]}
        for idx in (r["i"],r["j"],r["q"]):
            s=sites.loc[idx]
            for k in ("early","late"):
                v=set(per_season[k][(s.lon,s.lat,s.observer,s.year,s[k+"_date"])])
                parts[k].append(v)
            pooled=parts["early"][-1]|parts["late"][-1]
            if pooled!=set(s.species):raise ValueError("Visit split did not reproduce original inventory")
            parts["pooled"].append(pooled)
        counts={k:outcome(v,groups) for k,v in parts.items()}
        rows.append(dict(status=r["class"],route=r["route"],year=r["year"],cell=r["cell"],
                         shared_union=counts,**{k:difference(v) for k,v in counts.items()}))
    reports={}
    frame=pd.DataFrame(rows)
    for status,part in frame.groupby("status"):
        pooled=part.dropna(subset=["pooled"])
        both=part.dropna(subset=["early","late"]).copy()
        both["early_minus_late"]=both.early-both.late
        reports[status]=dict(pooled_original=summarize(pooled,["pooled"]),
                             common_both_visits=summarize(both,["early","late","early_minus_late","pooled"]))
    a.out.write_text(json.dumps(dict(rows=rows,summary=reports),default=lambda x:x.item(),
                                indent=2,allow_nan=False)+"\n",encoding="utf8")
    print(reports)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("stoc","cache","before","after","avonet","out"):p.add_argument("--"+k,type=Path,required=True)
    main(p.parse_args())
