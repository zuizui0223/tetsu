"""Compare French early-spring redetection along active railways and nonrail forest edges.

Arguments: edge_band_hwi input directory and railway_edges result directory.
"""
from pathlib import Path
import json
import sys

import numpy as np
import pandas as pd
from scipy.stats import t

src, dest = map(Path, sys.argv[1:])
panel = pd.read_pickle(src / "fr_early_panel.pkl").set_index("eventID")
lookup = panel.groupby(["lon", "lat", "observer", "year"]).groups
years = set(panel.year)
targets = ["Erithacus rubecula", "Parus major", "Phylloscopus collybita"]
rails = json.loads((src / "fr_early_rail_pairs.json").read_bytes())["rows"]
forest = json.loads((src / "fr_early_forest.json").read_bytes())
records = []
counts = {}
for arm, pairs in [("active", rails), ("forest_edge", forest)]:
    eligible, revisited = set(), set()
    for p in pairs:
        if p["status"] != arm or p["direction"] != "along" or p["year"] + 1 not in years:
            continue
        events = p["events"]
        pair = "|".join(sorted(events))
        if pair in eligible:
            continue
        eligible.add(pair)
        first = panel.loc[events]
        options = []
        for r in first.itertuples():
            visit_ids = lookup.get((r.lon, r.lat, r.observer, r.year+1), [])
            options.append([e for e in visit_ids if abs(panel.at[e,"doy"]-r.doy)<=7])
        joint = [(a,b) for a in options[0] for b in options[1] if panel.at[a,"date"]==panel.at[b,"date"]]
        if not joint:
            continue
        next_visits = min(joint, key=lambda ab: (sum(abs(panel.at[e,"doy"]-d) for e,d in zip(ab,first.doy)),ab))
        revisited.add(pair)
        for i,r in enumerate(first.itertuples()):
            for sp in targets:
                if sp in r.species:
                    same = int(sp in panel.at[next_visits[i],"species"])
                    other = int(sp in panel.at[next_visits[1-i],"species"])
                    records.append(dict(arm=arm,cell=str(p["cell"]),year=r.year,species=sp,focal=r.Index,
                                        peer=events[1-i],pair=pair,same=same,other=other,delta=same-other,
                                        doy=r.doy,distance=p["distance_m"],offset=p["offset_m"][i],
                                        peer_offset=p["offset_m"][1-i],tree=p["cover"][i][0],peer_tree=p["cover"][1-i][0]))
    counts[arm] = dict(eligible=len(eligible),revisited=len(revisited))
df = pd.DataFrame(records)
df.to_csv(dest/"france_edge_return_observations.csv",index=False)
def summarize(values):
    n = len(values)
    if not n:
        return dict(cells=0)
    m = float(values.mean())
    h = float(t.ppf(.975,n-1)*values.sem()) if n>1 else None
    return dict(cells=n,delta=m,ci95=[m-h,m+h] if h is not None else None)
key = ["arm","cell","year","species","focal"]
sites = df.groupby(key,as_index=False)[["same","other","delta"]].mean()
result = {"support":counts}
for arm, sub in sites.groupby("arm"):
    by = sub.groupby("cell")[["same","other","delta"]].mean()
    result[arm] = dict(**summarize(by.delta), same=float(by.same.mean()),other=float(by.other.mean()),site_species=len(sub))
# Equal weights for shared species within cell-year, years within cell, and cells.
block = sites.groupby(["cell","year","species","arm"]).delta.mean().unstack().dropna()
diff = block.active-block.forest_edge
result["common_blocks"] = dict(**summarize(diff.groupby(level=["cell","year"]).mean().groupby(level="cell").mean()),blocks=len(block))
# Match records of the same species from the same grid/year with similar survey date,
# interpoint distance, endpoint offsets and local tree cover. Use each focal event once per species.
limits = pd.Series(dict(doy=7,distance=250,offset=150,peer_offset=150,tree=.25,peer_tree=.25))
accepted = []
for _, group in df.groupby(["cell","year","species"]):
    left = group[group.arm=="active"]
    right = group[group.arm=="forest_edge"]
    candidates = []
    for i,a in left.iterrows():
        gaps = (right[limits.index]-a[limits.index].astype(float)).abs()/limits
        for j, cost in gaps[gaps.le(1).all(axis=1)].sum(axis=1).items():
            candidates.append((cost,i,j))
    used = set()
    for cost,i,j in sorted(candidates):
        a,b = df.loc[i],df.loc[j]
        if a.focal in used or b.focal in used:
            continue
        used.update([a.focal,b.focal])
        accepted.append(dict(cell=a.cell,year=int(a.year),species=a.species,rail_focal=a.focal,
                             forest_focal=b.focal,rail_peer=a.peer,forest_peer=b.peer,delta=int(a.delta-b.delta)))
m = pd.DataFrame(accepted)
result["matched"] = {"records":len(m),**(summarize(m.groupby("cell").delta.mean()) if len(m) else {"cells":0}),"pairs":accepted}
expected = json.loads((dest/"france_crosswidth_return.json").read_bytes())["return"]["all"]["pooled"]
assert np.isclose(result["active"]["delta"],expected["delta"])
(dest/"france_edge_return_comparison.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n",encoding="utf8")
print(json.dumps({**result,"matched":{k:v for k,v in result["matched"].items() if k!="pairs"}},indent=2))
