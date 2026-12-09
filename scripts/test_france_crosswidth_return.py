"""France active-rail matched counts: cross-track treeless width and next-spring redetection."""
from pathlib import Path
import json
import sys
import numpy as np
import pandas as pd
from pyproj import Transformer
from scipy.stats import t
from shapely.geometry import Point, LineString
from hwi_directional_geometry import lines, nearest, tangent
from forest_edge_rail_pairs import query

src, dest = map(Path, sys.argv[1:])
work = src / "edge_band_hwi"
species = ["Erithacus rubecula", "Parus major", "Phylloscopus collybita"]
net = lines(src / "directional_hwi/sncf_2018.geojson", True)
proj = Transformer.from_crs(4326, 2154, always_xy=True)
inv = Transformer.from_crs(2154, 4326, always_xy=True)
rows, transects = [], []
for season in ["early", "late"]:
    prefix = "fr_" + season
    panel = pd.read_pickle(work / (prefix + "_panel.pkl")).set_index("eventID")
    arm = json.loads((work / (prefix + "_cross_band_result.json")).read_bytes())["arms"]["active"]
    for row in arm["observations"]:
        if row["diff"] is None:
            continue
        geometry = row["geometry"]
        across = geometry["across"]
        pts = [Point(*proj.transform(*xy)) for xy in across["xy"]]
        idx = nearest(pts[0], net)
        assert idx == nearest(pts[1], net) and net[1][idx] == (across["route"], "active")
        line = net[0][idx]
        crossing = line.intersection(LineString(pts))
        assert crossing.geom_type == "Point"
        vx, vy = tangent(line, line.project(crossing))
        center = np.asarray(crossing.coords[0])
        transects.append([[(row["year"], *inv.transform(*(center + sign*d*np.array([-vy, vx]))))
                           for d in range(5, 200, 10)] for sign in [-1, 1]])
        item = dict(season=season, cell=str(row["cell"]), year=row["year"], route=across["route"],
                    along_events="|".join(sorted(row["events"]["along"])), across_events="|".join(sorted(row["events"]["across"])))
        for direction in ["along", "across"]:
            a, b = [set(panel.at[e, "species"]) for e in row["events"][direction]]
            shared = [int(sp in a & b) for sp in species]
            item[direction] = np.mean(shared)
            item.update({direction + "_" + sp: v for sp, v in zip(species, shared)})
            item[direction+"_tree"] = np.mean(np.asarray(geometry[direction]["cover"])[:, 0])
            item[direction+"_distance"] = geometry[direction]["distance_m"]
        item["contrast"] = item["along"] - item["across"]
        for sp in species:
            item[sp] = item["along_"+sp] - item["across_"+sp]
        rows.append(item)
values, tags = query({p for tran in transects for side in tran for p in side}, src/"forest_edge_hwi", src, memory_only=True)
for item, tran in zip(rows, transects):
    sides = []
    for side in tran:
        width = 0
        for p in side:
            if values[p] == 2:
                break
            if values[p] not in [1, 4, 5, 7, 8, 9, 11]:
                width = np.nan
                break
            width += 10
        sides.append(width)
    item["width"] = sum(sides)
    item["capped_sides"] = sides.count(200)
df = pd.DataFrame(rows)
df.to_csv(dest/"france_crosswidth_sets.csv", index=False)
outcomes = ["along", "across", "contrast", *species]
def slope(d):
    cols = ["width", "along_tree", "across_tree", "along_distance", "across_distance", *outcomes]
    z = (d[cols]-d.groupby("cell")[cols].transform("mean")).div(np.sqrt(d.groupby("cell").year.transform("size")), axis=0)
    w = z.width.to_numpy()/100
    nuisance = z.iloc[:, 1:5].to_numpy()
    residual = w - nuisance @ np.linalg.lstsq(nuisance, w, rcond=1e-10)[0]
    if np.linalg.norm(residual) < 1e-8 or len(d)-d.cell.nunique() <= np.linalg.matrix_rank(z.iloc[:, :5]):
        return None
    return residual @ z[outcomes].to_numpy()/(residual@residual)
result = {"width": {}, "tiles": tags, "return": {}}
for season, d in df.dropna(subset=["width"]).groupby("season"):
    cells = d.groupby("cell").size()
    value = slope(d)
    record = dict(sets=len(d), cells=len(cells), capped=int((d.capped_sides>0).sum()), median=float(d.width.median()),
                  varying_cells=int((d.groupby("cell").width.nunique()>1).sum()))
    if value is not None:
        omissions = [slope(d[d.cell!=c]) for c in cells[cells>1].index]
        record["estimate"] = dict(zip(outcomes,value))
        if len(omissions)>=3 and all(x is not None for x in omissions):
            half = np.std(omissions,axis=0)*np.sqrt(len(omissions)-1)*t.ppf(.975,len(omissions)-1)
            record["ci95"] = {k:[v-h,v+h] for k,v,h in zip(outcomes,value,half)}
    result["width"][season] = record

panel = pd.read_pickle(work/"fr_early_panel.pkl").set_index("eventID")
keys = ["lon","lat","observer","year"]
lookup = panel.groupby(keys).groups
matched = set(df[df.season=="early"].along_events)
pairs = json.loads((work/"fr_early_rail_pairs.json").read_bytes())["rows"]
follow = []
eligible = {"matched":set(),"all":set()}
for pair in pairs:
    if pair["status"]!="active" or pair["direction"]!="along" or pair["year"]+1 not in set(panel.year.unique()):
        continue
    pairid = "|".join(sorted(pair["events"]))
    eligible["all"].add(pairid)
    if pairid in matched:
        eligible["matched"].add(pairid)
    now = panel.loc[pair["events"]]
    future = []
    for event, row in now.iterrows():
        candidates = lookup.get((row.lon,row.lat,row.observer,row.year+1), [])
        future.append([e for e in candidates if abs(panel.at[e,"doy"]-row.doy)<=7])
    options = [(a,b) for a in future[0] for b in future[1] if panel.at[a,"date"]==panel.at[b,"date"]]
    if not options:
        continue
    after = min(options,key=lambda ab:(sum(abs(panel.at[e,"doy"]-d) for e,d in zip(ab,now.doy)),ab))
    for i, focal in enumerate(pair["events"]):
        for sp in species:
            if sp in now.iloc[i].species:
                follow.append(dict(pair=pairid,matched=pairid in matched,cell=str(pair["cell"]),year=pair["year"],focal=focal,
                                   peer=pair["events"][1-i],follow_focal=after[i],follow_peer=after[1-i],species=sp,
                                   same=int(sp in panel.at[after[i],"species"]),other=int(sp in panel.at[after[1-i],"species"])))
f = pd.DataFrame(follow)
f.to_csv(dest/"france_next_spring_records.csv",index=False)
for cohort in ["matched","all"]:
    sub = f[f.matched] if cohort=="matched" and len(f) else f
    info = {"eligible_pairs":len(eligible[cohort]),"informative_pairs":0}
    if len(sub):
        info["informative_pairs"] = sub.pair.nunique()
        sites = sub.groupby(["cell","focal","species"])[["same","other"]].mean().reset_index()
        for label, temp in [("pooled",sites),*sites.groupby("species")]:
            by = temp.groupby("cell")[["same","other"]].mean()
            diff = by.same-by.other
            average = float(diff.mean())
            info[label] = dict(site_species=len(temp),cells=len(by),same=float(by.same.mean()),other=float(by.other.mean()),delta=average)
            if len(by)>1:
                half = float(t.ppf(.975,len(by)-1)*diff.sem())
                info[label]["ci95"] = [average-half,average+half]
    result["return"][cohort] = info
(dest/"france_crosswidth_return.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n",encoding="utf8")
