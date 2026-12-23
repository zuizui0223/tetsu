"""Test pre-completion disperser records against subsequent matched tree records."""
import argparse
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd
from pyproj import Geod, Transformer
from scipy.stats import hypergeom

DOCS = Path(__file__).resolve().parents[1] / "docs/railway_edges"


def bird_runs(work, pairs):
    keys = ["CountryNum", "StateNum", "Route"]
    routes = pd.read_csv(work / "Routes.csv", encoding="latin1")
    w = pd.read_csv(work / "Weather.csv", encoding="latin1", low_memory=False)
    runs = w[w.RunType.eq(1)].merge(routes[keys + ["Longitude", "Latitude"]], on=keys, validate="many_to_one")
    geo = Transformer.from_crs(4326, 6933, always_xy=True)
    def grid(lon, lat):
        x, y = geo.transform(lon, lat)
        return ((x + 17400000) // 200000) * 100 + (y + 7400000) // 200000
    lon, lat = runs.Longitude.to_numpy(), runs.Latitude.to_numpy()
    runs["cell"] = grid(lon, lat)
    inside = np.ones(len(runs), bool)
    for direction in (0, 90, 180, 270):
        x, y, _ = Geod(ellps="WGS84").fwd(lon, lat, np.full(len(lon), direction), np.full(len(lon), 9000))
        inside &= grid(x,y) == runs.cell
    target = {(100*c[0]+c[1], y) for p in pairs for c in (p["case"],p["control"]) for y in (p["year"]-1,p["year"]-2)}
    runs = runs[inside & pd.MultiIndex.from_frame(runs[["cell","Year"]]).isin(target)]
    assert not runs.duplicated(keys + ["Year"]).any()
    selected = set(runs.RouteDataID)
    tax = pd.read_csv(work / "SpeciesList.csv", encoding="latin1")
    names = (tax.Genus.str.strip()+" "+tax.Species.str.strip()).set_axis(tax.AOU)
    pieces = []
    stops = [f"Stop{i}" for i in range(1,11)]
    with ZipFile(work / "50-StopData.zip") as z:
        for entry in z.namelist():
            if entry.endswith(".csv"):
                for chunk in pd.read_csv(z.open(entry),usecols=["RouteDataID","AOU",*stops],chunksize=150000):
                    part = chunk[chunk.RouteDataID.isin(selected)]
                    pieces.append(part.loc[part[stops].gt(0).any(axis=1),["RouteDataID","AOU"]])
    detections = pd.concat(pieces).drop_duplicates()
    assert set(detections.RouteDataID)==selected
    detections["bird"] = detections.AOU.map(names)
    return runs, detections.merge(runs[["RouteDataID","cell","Year"]],on="RouteDataID",validate="many_to_one")


def persistent_records(work,pairs,runs,obs):
    from scipy.stats import spearmanr
    links=pd.read_csv(work/"seed_macro/global_links.csv").query("region == 'Nearctic'").groupby("plant").bird.agg(set)
    with ZipFile(work/"seed_macro/global_trees.zip") as z:
        tax=pd.read_csv(z.open("taxon.txt"),sep="\t",low_memory=False)
    tax=tax[tax.taxonRank.eq("species")&tax.taxonomicStatus.eq("accepted")]
    trees=set(tax.genus+" "+tax.specificEpithet)
    counts=pd.read_csv(work/"seed_macro/global_annual_counts.csv.gz")
    counts=counts[counts.species.isin(trees)]
    rows=[]
    for pair in pairs:
        yr=pair["year"]
        periods=[]
        birds=[]
        for label in ("case","control"):
            x,y=pair[label]
            cell=100*x+y
            site=counts[counts.cell.eq(cell)]
            for offset in (-2,1,3):
                periods.append(site[site.year.between(yr+offset,yr+offset+1)].groupby("species").records.sum())
            surveys=runs[runs.cell.eq(cell)&runs.Year.between(yr-2,yr-1)]
            birds.append((len(surveys),obs[obs.RouteDataID.isin(surveys.RouteDataID)]))
        tab=pd.concat(periods,axis=1).fillna(0)
        totals=tab.sum().to_numpy()
        depth=int(min(totals))
        record=dict(case=pair["case"],control=pair["control"],depth=depth,year=yr)
        rows.append(record)
        if depth<20:
            continue
        tab=tab[tab.index.isin(links.index)]
        if len(tab)<3:
            continue
        prob=hypergeom.sf(0,totals,tab.to_numpy(),depth)
        record["trees"]=len(tab)
        for k,label in enumerate(("case","control")):
            n,b=birds[k]
            if n<3:
                continue
            freq=[b[b.bird.isin(links[sp])].RouteDataID.nunique()/n for sp in tab.index]
            a,c,d=prob[:,3*k:3*k+3].T
            persistent=(1-a)*c*d
            if len(set(freq))>1 and len(set(persistent))>1:
                record[label+"_rho"]=float(spearmanr(freq,persistent).statistic)
        if "case_rho" in record and "control_rho" in record:
            record["contrast"]=record["case_rho"]-record["control_rho"]
    return rows


if __name__ == "__main__":
    p=argparse.ArgumentParser()
    p.add_argument("work",type=Path)
    args=p.parse_args()
    pairs=json.loads((DOCS/"us_seed_cessation_macro.json").read_bytes())["pairs"]
    runs,obs=bird_runs(args.work/"bbs_replication",pairs)
    runs[["RouteDataID","cell","Year"]].to_csv(args.work/"seed_macro/pre_bbs_runs.csv",index=False)
    obs.to_csv(args.work/"seed_macro/pre_bbs_obs.csv",index=False)
    rows=persistent_records(args.work,pairs,runs,obs)
    (DOCS/"us_preclosure_partner_persistence.json").write_text(json.dumps(rows,indent=2,allow_nan=False),encoding="utf8")
