"""Paired permanent forest plots and historical bird-route surveys on the US 200-km frame."""
import argparse
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from pyproj import Transformer
import requests
from scipy.stats import spearmanr
from shapely.geometry import box, shape

DOCS = Path(__file__).resolve().parents[1] / "docs/railway_edges"
BASE = "https://apps.fs.usda.gov/fia/datamart/CSV/"
STATES = "AL AK AZ AR CA CO CT DE DC FL GA HI ID IL IN IA KS KY LA ME MD MA MI MN MS MO MT NE NV NH NJ NM NY NC ND OH OK OR PA RI SC SD TN TX UT VT VA WA WV WI WY".split()
FIPS = "01 02 04 05 06 08 09 10 11 12 13 15 16 17 18 19 20 21 22 23 24 25 26 27 28 29 30 31 32 33 34 35 36 37 38 39 40 41 42 44 45 46 47 48 49 50 51 53 54 55 56".split()


def fetch(path,url):
    if not path.exists():
        r=requests.get(url,timeout=180)
        r.raise_for_status()
        tmp=path.with_suffix(".partial")
        tmp.write_bytes(r.content)
        tmp.replace(path)
    return path


def inventory(cache,pairs):
    cache.mkdir(exist_ok=True)
    cells = {tuple(p[c]) for p in pairs for c in ("case","control")}
    grid=Transformer.from_crs(6933,4326,always_xy=True)
    extent=[box(*grid.transform_bounds(x*200000-17400000,y*200000-7400000,(x+1)*200000-17400000,(y+1)*200000-7400000)) for x,y in cells]
    boundaries=json.loads(fetch(cache/"states.json","https://raw.githubusercontent.com/PublicaMundi/MappingAPI/master/data/geojson/us-states.json").read_bytes())
    abbr=dict(zip(FIPS,STATES))
    states=[abbr[s["id"]] for s in boundaries["features"] if s["id"] in abbr and any(shape(s["geometry"]).intersects(c) for c in extent)]
    # DC has no standalone inventory file.
    states=[s for s in states if s!="DC"]
    ref=pd.read_csv(fetch(cache/"REF_SPECIES.csv",BASE+"REF_SPECIES.csv"),encoding="latin1")
    names=(ref.GENUS+" "+ref.SPECIES).set_axis(ref.SPCD)
    fwd=Transformer.from_crs(4326,6933,always_xy=True)
    def read(state):
        cols=["CN","PREV_PLT_CN","MEASYEAR","DESIGNCD","PLOT_STATUS_CD","LAT","LON"]
        plots=pd.read_csv(fetch(cache/f"{state}_PLOT.zip",BASE+f"{state}_PLOT.zip"),usecols=cols,dtype={"CN":str,"PREV_PLT_CN":str})
        plots=plots[plots.MEASYEAR.between(2012,2024)&plots.PLOT_STATUS_CD.eq(1)].copy()
        x,y=fwd.transform(plots.LON,plots.LAT)
        xx=x+17400000
        yy=y+7400000
        plots["cell"]=(xx//200000*100+yy//200000).astype(int)
        plots=plots[plots.cell.isin({x*100+y for x,y in cells}) & (xx%200000>2000)&(xx%200000<198000)&(yy%200000>2000)&(yy%200000<198000)]
        seedlings=pd.read_csv(fetch(cache/f"{state}_SEEDLING.zip",BASE+f"{state}_SEEDLING.zip"),usecols=["PLT_CN","SPCD","TREECOUNT_CALC","TREECOUNT"],dtype={"PLT_CN":str})
        s=seedlings[seedlings.PLT_CN.isin(plots.CN)&seedlings.TREECOUNT_CALC.fillna(seedlings.TREECOUNT).gt(0)].copy()
        s["species"]=s.SPCD.map(names)
        return plots,s[["PLT_CN","species"]].dropna().drop_duplicates()
    with ThreadPoolExecutor(6) as pool:
        rows=list(pool.map(read,states))
    return pd.concat([r[0] for r in rows]),pd.concat([r[1] for r in rows]),states
def test(work,pairs,plots,seedlings):
    runs=pd.read_csv(work/"seed_macro/pre_bbs_runs.csv")
    obs=pd.read_csv(work/"seed_macro/pre_bbs_obs.csv")
    links=pd.read_csv(work/"seed_macro/global_links.csv").query("region == 'Nearctic'").groupby("plant").bird.agg(set)
    # Fixed species universe: at least one BBS taxonomic code and a Nearctic interaction.
    tax=pd.read_csv(work/"bbs_replication/SpeciesList.csv",encoding="latin1")
    recognized=set(tax.Genus.str.strip()+" "+tax.Species.str.strip())
    partners={sp:b&recognized for sp,b in links.items() if b&recognized}
    plots=plots[plots.CN.isin(seedlings.PLT_CN)]
    matched=plots.merge(plots,left_on="PREV_PLT_CN",right_on="CN",suffixes=("_post","_pre"),validate="many_to_one")
    matched=matched[matched.cell_post.eq(matched.cell_pre)&matched.DESIGNCD_post.eq(matched.DESIGNCD_pre)]
    data=seedlings[seedlings.species.isin(partners)].groupby("species").PLT_CN.agg(set).to_dict()
    richness=seedlings.groupby("PLT_CN").species.nunique()
    out=[]
    for p in pairs:
        yr=p["year"]
        sides=[]
        for pos in ("case","control"):
            i,j=p[pos]
            cell=100*i+j
            frame=matched[matched.cell_post.eq(cell)&matched.MEASYEAR_pre.between(yr-2,yr-1)&matched.MEASYEAR_post.between(yr+1,yr+4)]
            assert not frame.CN_pre.duplicated().any() and not frame.CN_post.duplicated().any()
            surveys=runs[runs.cell.eq(cell)&runs.Year.between(yr-2,yr-1)]
            birds=obs[obs.RouteDataID.isin(surveys.RouteDataID)]
            sides.append((frame,surveys,birds))
        record=dict(year=yr,case=p["case"],control=p["control"],plots=[len(f) for f,_,_ in sides],bird_surveys=[len(s) for _,s,_ in sides],species=[])
        if min(record["plots"])>=10:
            changes=[float((f.CN_post.map(richness)-f.CN_pre.map(richness)).mean()) for f,_,_ in sides]
            record["seedling_richness_change"]=changes
        out.append(record)
        if min(record["plots"])<1 or min(record["bird_surveys"])<1:
            continue
        for species,ids in sorted(data.items()):
            row=[]
            for frame,surveys,birds in sides:
                pre=frame.CN_pre.isin(ids)
                post=frame.CN_post.isin(ids)
                if not pre.any() or pre.all():
                    break
                detect=birds[birds.bird.isin(partners[species])].RouteDataID.nunique()/len(surveys)
                row.append(dict(pre=int(pre.sum()),post=int(post.sum()),gains=int((~pre&post).sum()),opportunities=int((~pre).sum()),bird_detection=detect))
            if len(row)==2:
                record["species"].append(dict(tree=species,case=row[0],control=row[1]))
        if min(record["plots"])<10 or min(record["bird_surveys"])<3 or len(record["species"])<3:
            continue
        rho=[]
        for side in ("case","control"):
            rows=[r[side] for r in record["species"]]
            a=[r["bird_detection"] for r in rows]
            b=[r["gains"]/r["opportunities"] for r in rows]
            if len(set(a))>1 and len(set(b))>1:
                rho.append(float(spearmanr(a,b).statistic))
        if len(rho)==2:
            record.update(rho_case=rho[0],rho_control=rho[1],contrast=rho[0]-rho[1])
    return out


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work",type=Path)
    args=parser.parse_args()
    pairs=json.loads((DOCS/"us_seed_cessation_macro.json").read_bytes())["pairs"]
    plots,seedlings,states=inventory(args.work/"seed_macro/fia",pairs)
    rows=test(args.work,pairs,plots,seedlings)
    (DOCS/"us_disperser_seedling_recovery.json").write_text(json.dumps(dict(states=states,pairs=rows),indent=2,allow_nan=False),encoding="utf8")
