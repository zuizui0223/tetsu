"""Validate the plant–bird association with the historical EBCC atlas and French STOC."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd
import requests
import shapely
from pyproj import Transformer
from scipy.stats import t

from analyze_bbs_rail_validation import CONTEXT, CROSS, PLANT_EFFORT, REACH, presence, similarity
from build_bbs_rail_validation import AVONET, DOCS, YEARS, write_compressed
from analyze_plant_bird_bridge import ridge_predict


SOURCES = {
    "ebcc": ("ebba1.zip", "https://orphans.gbif.org/NL/c779b049-28f3-4daf-bbf4-0a40830819b6.137.zip"),
    "stoc": ("stoc.zip", "https://apt-inpn.gbif.fr/dataset/75444185-2A1C-4086-E053-2614A8C05C76"),
}
ARCHIVE_SHA256 = {
    "ebcc": "8b0ed734f23c16660ecba95aad8233e5d7bf89dab5a260cadef90430fce35d5b",
    "stoc": "85ede3c89c94a6cda93b86517480d2b98fd8eb796f5e8b9f881993b62023bbf4",
}
CAPSULE = DOCS / "european_breeding_incidences.json.gz"
PROJECT = Transformer.from_crs(4326, 6933, always_xy=True)
TERMS = ["flora", *REACH]


def fetch(path, url):
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        temp = path.with_suffix(".part")
        with requests.get(url, stream=True, timeout=120) as r, temp.open("wb") as f:
            r.raise_for_status()
            for data in r.iter_content(1024 * 1024):
                f.write(data)
        temp.replace(path)
    return path


def cellids(lon, lat):
    x, y = PROJECT.transform(lon, lat)
    return list(map(tuple, np.floor((np.column_stack([x,y]) + [17400000,7400000])/200000).astype(int).tolist()))


def landscape():
    read = lambda name: json.loads(gzip.decompress((DOCS/name).read_bytes()))["rows"]
    frame = {tuple(map(tuple,r["edge"])): {} for r in read("plant_bird_bridge_inputs.json.gz")
             if r["block"][0] == "Europe"}
    for r in read("bbs_landscape_frame.json.gz"):
        e = tuple(map(tuple,r["edge"]))
        if e in frame:
            frame[e][r["year"]] = {"edge": e, "block": tuple(r["block"]),
                                  **{k:r[k] for k in CONTEXT+CROSS+REACH+["photo_low","photo_high"]}}
    for r in read("plant_bird_bridge_inputs.json.gz"):
        e = tuple(map(tuple,r["edge"]))
        if e in frame:
            frame[e][r["year"]].update(flora=r["full"]["plant_jaccard"],
                                       **{k:r["full"][k] for k in PLANT_EFFORT})
    assert len(frame)==86 and all(set(ys)==set(YEARS) for ys in frame.values())
    # One row per spatial edge: the historical atlas has no three annual replicates.
    d = pd.DataFrame([r for ys in frame.values() for r in ys.values()])
    return d.groupby(["edge","block"],as_index=False,sort=False).mean(numeric_only=True)


def summarize_units(units, records, traits):
    r=records[["unit","year","species"]].merge(units[["unit","cell","year"]],on=["unit","year"],validate="many_to_one")
    r=r.drop_duplicates(["unit","year","species"])
    matched=r[r.species.isin(traits)].copy()
    matched["guild"]=np.where(matched.species.map(traits)<21,"low","high")
    counts=matched.groupby(["cell","year","guild","species"]).size()
    groups=units.groupby(["cell","year"]).size()
    rows=[]
    for (cell,year),n in groups.items():
        by_group={g:{} for g in ["low","high"]}
        if (cell,year) in counts.index.droplevel(["guild","species"]):
            for (g,sp),k in counts.xs((cell,year),level=["cell","year"]).items():
                by_group[g][sp]=int(k)
        rows.append(dict(cell=cell,year=int(year),routes=int(n),**by_group))
    audit=dict(units=units.unit.nunique(),cells=units.cell.nunique(),unit_year_species=len(r),
               matched_unit_year_species=len(matched),species=r.species.nunique(),
               matched_species=matched.species.nunique(),unmatched_species=sorted(set(r.species)-set(matched.species)))
    return dict(rows=rows,audit=audit)


def atlas(path, cells, traits):
    with ZipFile(path) as z:
        cols=["decimalLongitude","decimalLatitude","samplingEffort","scientificName","footprintWKT",
              "occurrenceStatus","year"]
        df=pd.read_csv(z.open("occurrence.txt"),usecols=cols,sep="\t",low_memory=False)
    assert set(df.year)=={"1972-1995"}
    sites=df[["decimalLongitude","decimalLatitude","samplingEffort","footprintWKT"]].drop_duplicates().copy()
    assert not sites.duplicated(["decimalLongitude","decimalLatitude"]).any()
    sites=sites[sites.samplingEffort.eq("good coverage")].copy()
    sites["cell"]=cellids(sites.decimalLongitude,sites.decimalLatitude)
    sites=sites[sites.cell.isin(cells)].copy()
    geo=shapely.from_wkt(sites.footprintWKT)
    vertices,indices=shapely.get_coordinates(geo,return_index=True)
    matches=[a==b for a,b in zip(cellids(vertices[:,0],vertices[:,1]),sites.cell.to_numpy()[indices])]
    sites=sites.iloc[np.flatnonzero(np.bincount(indices,weights=~np.array(matches))==0)].copy()
    sites["unit"]=np.arange(len(sites))
    sites["year"]=0
    positives=df[df.occurrenceStatus.isin(["confirmed breeding","probable breeding","possible breeding"])]
    sub=positives[["decimalLongitude","decimalLatitude","scientificName"]].merge(
        sites[["decimalLongitude","decimalLatitude","unit","year"]],
        on=["decimalLongitude","decimalLatitude"],validate="many_to_one")
    summary=summarize_units(sites,sub.rename(columns={"scientificName":"species"}),traits)
    summary["audit"].update(source_rows=len(df),unique_50km_centers=df.groupby(["decimalLongitude","decimalLatitude"]).ngroups,
                            years="1972-1995", native_status=df.occurrenceStatus.value_counts().to_dict(),
                            native_effort=df.samplingEffort.value_counts().to_dict())
    return summary


def french(path, cells, traits):
    ys=[2019,2020,2021]
    native=Counter()
    parts=[]
    target_cols=["eventDate","class","taxonRank","occurrenceStatus","decimalLongitude",
                 "decimalLatitude","scientificName"]
    with ZipFile(path) as z:
        for d in pd.read_csv(z.open("Occurrence.txt"),sep=";",usecols=target_cols,chunksize=150000,low_memory=False):
            dates=d.eventDate.fillna("")
            native.update(dates.str[:4].value_counts().to_dict())
            spring=dates.str[5:10].between("04-01","06-15")
            valid=dates.str[:4].isin(map(str,ys)) & spring & d["class"].eq("Aves") & d.occurrenceStatus.eq("Présent")
            g=d[valid & d.taxonRank.isin(["Species","SubSpecies","Subspecies"])].dropna(subset=["decimalLongitude","decimalLatitude","scientificName"]).copy()
            if g.empty:continue
            g["cell"]=cellids(g.decimalLongitude,g.decimalLatitude)
            g=g[g.cell.isin(cells)].copy()
            g["unit"]=list(zip(g.decimalLongitude,g.decimalLatitude))
            g["year"]=g.eventDate.str[:4].astype(int)
            g["early"]=g.eventDate.str[5:10].le("05-08")
            g["species"]=g.scientificName.str.extract(r"^([A-Z][a-z-]+ [a-z-]+)",expand=False)
            parts.append(g[["cell","unit","year","early","species"]].dropna().drop_duplicates())
    r=pd.concat(parts,ignore_index=True).drop_duplicates()
    u=r.groupby(["unit","year","cell"],as_index=False).early.nunique()
    u=u[u.early==2].copy()
    u=u[u.groupby("unit").year.transform("nunique")==3].copy()
    u=u[u.groupby(["cell","year"]).unit.transform("size")>=2].copy()
    summary=summarize_units(u,r,traits)
    summary["audit"].update(native_year_counts=dict(sorted(native.items())),years=ys,
                            coordinates_spring_candidates=r.unit.nunique())
    return summary


def design(df, controls, targets):
    columns=controls+TERMS+targets
    by=df.groupby("block")
    m=(df[columns]-by[columns].transform("mean")).to_numpy()
    m/=np.sqrt(by.flora.transform("size").to_numpy())[:,None]
    nuisance=m[:,:len(controls)]
    joint=m[:,len(controls):]
    res=joint-nuisance@np.linalg.lstsq(nuisance,joint,rcond=1e-10)[0]
    x=res[:,:len(TERMS)]
    df_res=len(df)-by.ngroups-np.linalg.matrix_rank(m[:,:len(controls)+len(TERMS)],tol=1e-9)
    if df_res<=0 or np.linalg.matrix_rank(x,tol=1e-9)<len(TERMS):return None
    return np.linalg.lstsq(x,res[:,len(TERMS):],rcond=1e-10)[0]


def fit(df, controls, targets):
    iqr=(df[TERMS].quantile(.75)-df[TERMS].quantile(.25)).to_numpy()
    fit0=design(df,controls,targets)
    if fit0 is None:return {"estimable":False}
    groups=df.groupby("block").size()
    informative=[b for b,n in groups.items() if n>1]
    samples=[]
    for b in informative:
        remain=df[df.block.map(lambda k:k!=b)]
        if remain.empty:continue
        f=design(remain,controls,targets)
        if f is not None:samples.append(f*iqr[:,None])
    est=fit0*iqr[:,None]
    interval=None
    if len(samples)==len(informative) and len(samples)>=3:
        theta=np.stack(samples)
        margin=t.ppf(.975,len(samples)-1)*np.sqrt((len(samples)-1)*np.mean((theta-theta.mean(axis=0))**2,axis=0))
        interval=np.stack([est-margin,est+margin],axis=-1).tolist()
    return dict(estimable=True,terms=TERMS,targets=targets,iqr=iqr.tolist(),estimates=est.tolist(),
                intervals=interval,estimable_omissions=len(samples))


def prediction(df, controls):
    blocks=sorted(set(df.block))
    if len(blocks)<2:return {"estimable":False}
    g=df.block.map({b:i for i,b in enumerate(blocks)}).to_numpy()
    y=df[["bird_low"]].to_numpy()
    losses={}
    for name,extras in {"context":[], "context_flora":["flora"], "context_reach":REACH,
                        "context_flora_reach":TERMS}.items():
        x=df[controls+extras].to_numpy()
        mse=[]
        for i in range(len(blocks)):
            train=g!=i
            pred=ridge_predict(x[train],y[train],g[train],np.zeros(sum(train)),x[~train])
            mse.append(float(np.mean((y[~train]-pred)**2)))
        losses[name]=mse
    comparison={}
    for label,a,b in [("flora","context","context_flora"),("reach_after_flora","context_flora","context_flora_reach"),
                      ("flora_over_reach","context_reach","context_flora")]:
        l1,l2=np.array(losses[a]),np.array(losses[b])
        comparison[label]=dict(mean_mse_improvement_pct=float(100*(1-l2.mean()/l1.mean())),
                              improvements_by_block_pct=(100*(1-l2/l1)).tolist(),improved_blocks=int(sum(l2<l1)))
    return dict(estimable=True,blocks=blocks,mse=losses,comparison=comparison)


def compare(frame,data):
    scores={(tuple(s["cell"]),s["year"]):presence(s) for s in data["rows"] if s["routes"]>=2}
    years=sorted({year for _,year in scores})
    values=[]
    for i,row in frame.iterrows():
        e=row.edge
        sets=[(scores.get((e[0],y)),scores.get((e[1],y))) for y in years]
        if not sets or not all(a and b for a,b in sets):continue
        sims=[[similarity(a[g],b[g]) for g in ["low","high"]] for a,b in sets]
        if any(v is None for s in sims for v in s):continue
        low,high=np.mean(sims,axis=0)
        values.append(dict(row,bird_low=low,bird_high=high,bird_difference=low-high,
                           photo_difference=row.photo_low-row.photo_high))
    d=pd.DataFrame(values)
    targets=["bird_low","bird_high","bird_difference","photo_low","photo_high","photo_difference"]
    b=d.groupby("block").size()
    used_cells={c for e in d.edge for c in e}
    support_units=[r["routes"] for r in data["rows"] if tuple(r["cell"]) in used_cells and r["year"]==years[0]]
    return dict(edges=len(d),cells=len(used_cells),blocks=len(b),final_units=sum(support_units),
                units_per_used_cell_range=[min(support_units),max(support_units)],
                informative_blocks=int((b>1).sum()),block_sizes={str(k):int(n) for k,n in b.items()},
                main=fit(d,CONTEXT+CROSS,targets),
                effort=fit(d,CONTEXT+CROSS+PLANT_EFFORT,targets),
                region_prediction=prediction(d,CONTEXT+CROSS),
                effort_region_prediction=prediction(d,CONTEXT+CROSS+PLANT_EFFORT))


def main(args):
    frame=landscape()
    if args.rebuild or not CAPSULE.is_file():
        work=args.cache
        path=fetch(work/"avonet_official.xlsx",AVONET)
        assert hashlib.md5(path.read_bytes()).hexdigest()=="1445afdcfb6df784010c2ca034544bc8"
        traits=pd.read_excel(path,sheet_name="AVONET1_BirdLife",usecols=["Species1","Hand-Wing.Index"]).dropna()
        lookup=traits.set_index("Species1")["Hand-Wing.Index"].to_dict()
        cells={c for edge in frame.edge for c in edge}
        out={}
        for k,fn in [("ebcc",atlas),("stoc",french)]:
            name,url=SOURCES[k]; p=fetch(work/name,url)
            with p.open("rb") as f:
                sha=hashlib.sha256()
                for chunk in iter(lambda:f.read(4*1024*1024),b""): sha.update(chunk)
            if sha.hexdigest() != ARCHIVE_SHA256[k]:
                raise ValueError(f"{p} differs from the archive used in this study (expected {ARCHIVE_SHA256[k]})")
            out[k]=fn(p,cells,lookup)
            out[k]["audit"].update(source=url,sha256=sha.hexdigest())
        write_compressed(CAPSULE,out)
    data=json.loads(gzip.decompress(CAPSULE.read_bytes()))
    results={k:dict(audit=v["audit"],**compare(frame,v)) for k,v in data.items()}
    (DOCS/"european_breeding_validation.json").write_text(json.dumps(results,indent=2,allow_nan=False)+"\n",encoding="utf8")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("cache",type=Path)
    p.add_argument("--rebuild",action="store_true")
    main(p.parse_args())
