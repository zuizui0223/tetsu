"""Link independent BBS counts to bird diets and potential food plants on a fixed geography."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
from zipfile import ZipFile

import numpy as np
import pandas as pd
from pyproj import Transformer
from scipy.stats import t
from threadpoolctl import threadpool_limits

import analyze_bbs_rail_validation as bbs
sys.path.insert(0,str(bbs.DOCS/"timed_cessation"))
from compare import source as event_records
from observations import REGIONS as EVENT_CELLS, YEARS as EVENT_YEARS

DIET_SHA = "7174a442b230e02efbf9aea69a74f8a1956903053dce7b0a31fa622a0e6b0dec"
DIET_URL = "https://raw.githubusercontent.com/hurlbertlab/dietdatabase/48c75a518f069f814274fc13c85245ebe4817453/AvianDietDatabase.txt"


def guild_fit(frame, detection, niches):
    groups = {"fruit_seed":{"Frugivore","Granivore"}, "invertebrate":{"Invertivore"}}
    rows = []
    for edge,year in zip(frame.edge,frame.year):
        values = {}
        for group,labels in groups.items():
            sides = [{s:p for s,p in detection[c,year].items() if niches[s] in labels} for c in edge]
            if min(map(len,sides))>=2:
                values[group] = bbs.similarity(*sides)
        rows.append(values)
    d = pd.concat([frame.reset_index(drop=True),pd.DataFrame(rows)],axis=1)
    d = bbs.complete(d,list(groups))
    d["fruit_seed_minus_invertebrate"] = d.fruit_seed-d.invertebrate
    iqr = float(d.flora.quantile(.75)-d.flora.quantile(.25))
    controls = bbs.CONTEXT+bbs.CROSS+bbs.REACH+bbs.PLANT_EFFORT
    targets = [*groups,"fruit_seed_minus_invertebrate"]
    coefs = None
    if len(d) and bbs.estimate(d,controls,["flora"],targets) is not None:
        coefs = bbs.associations(d,controls,["flora"],targets,lambda z:z*iqr)
    candidate = pd.DataFrame(rows)
    return dict(eligible_year_edges={g:int(candidate.get(g,pd.Series(dtype=float)).notna().sum()) for g in groups},
                support=bbs.support(d) if len(d) else {"edges":0},flora_iqr=iqr if len(d) else None,
                association=coefs)


def plants(path, allowed):
    with ZipFile(path) as z:
        header_name = next(n for n in z.namelist() if "sPlotOpen_header" in n)
        data_name = next(n for n in z.namelist() if "sPlotOpen_DT" in n)
        cols = ["PlotObservationID","Latitude","Longitude","Location_uncertainty","Date_of_recording"]
        h = pd.read_csv(z.open(header_name),sep="\t",usecols=cols,encoding="latin1")
        h["year"] = pd.to_numeric(h.Date_of_recording.str.extract(r"^(\d{4})")[0],errors="coerce")
        h = h[h.year.notna() & h.Location_uncertainty.between(0,10000)].dropna(subset=["Longitude","Latitude"]).copy()
        x,y = Transformer.from_crs(4326,6933,always_xy=True).transform(h.Longitude,h.Latitude)
        h["cell"] = list(map(tuple,np.floor((np.column_stack((x,y))+[17400000,7400000])/200000).astype(int)))
        h = h[h.cell.isin(allowed)].copy()
        assert h.PlotObservationID.is_unique
        hits = []
        for chunk in pd.read_csv(z.open(data_name),sep="\t",usecols=["PlotObservationID","Species"],
                                 chunksize=150000,encoding="latin1"):
            m = chunk[chunk.PlotObservationID.isin(h.PlotObservationID)].dropna().copy()
            m["genus"] = m.Species.str.extract(r"^([A-Z][a-z]+)(?:\s|$)")[0]
            hits.append(m[["PlotObservationID","genus"]].dropna().drop_duplicates())
    data = pd.concat(hits).drop_duplicates().merge(h[["PlotObservationID","cell"]],validate="many_to_one")
    h = h[h.PlotObservationID.isin(data.PlotObservationID)]
    n = h.groupby("cell").size()
    counts = data.groupby(["cell","genus"]).size()
    det = {}
    for cell,m in n.items():
        if m>=2:
            det[cell] = {g:1-(m-v)*(m-v-1)/(m*(m-1)) for g,v in counts.xs(cell,level=0).items()}
    return det,h


def double_center(m, weights):
    centered = m-m.mean(axis=0)
    return centered-(centered@weights)[:,None]


def food_association(x,y,blocks,niches):
    def calc(a,b,region):
        labels,idx,n = np.unique(region,return_inverse=True,return_counts=True)
        w = 1/(len(labels)*n[idx])
        c,d = double_center(a,w),double_center(b,w)
        denom = np.sum(c*c*w)
        if denom<=1e-12:
            raise ValueError("No remaining variation in food genera")
        return np.sum(c*d*w)/denom*.10,c,d,w,denom
    obs,c,d,w,den = calc(x,y,blocks)
    labs = np.unique(blocks)
    jack = np.array([calc(x[:,blocks!=k],y[:,blocks!=k],blocks[blocks!=k])[0] for k in labs])
    se = np.sqrt((len(jack)-1)*np.mean((jack-jack.mean())**2))
    margin = t.ppf(.975,len(jack)-1)*se
    # Relabel whole food lists within feeding guild. Centering commutes with this row permutation.
    rng = np.random.default_rng(20261202)
    groups = [np.where(niches==k)[0] for k in np.unique(niches)]
    scores = []
    for _ in range(1999):
        ix = np.arange(len(niches))
        for ids in groups:
            ix[ids] = rng.permutation(ids)
        scores.append(float(.10*np.sum(c[ix]*d*w)/den))
    return dict(estimate_per_point10=float(obs),block_delete_interval=[float(obs-margin),float(obs+margin)],
                food_label_null_median=float(np.median(scores)),food_label_null95=np.quantile(scores,[.025,.975]).tolist(),
                one_sided_p=(1+int(np.sum(np.array(scores)>=obs-1e-13)))/(1+len(scores)),
                swappable_species=sum(len(ids) for ids in groups if len(ids)>1))


def spanish_event(cache):
    path = cache/"FRUGINT_18016801.zip"
    assert hashlib.md5(path.read_bytes()).hexdigest()=="c7aa8540b63447d39f7012d5096d207a"
    with ZipFile(path) as z:
        links = pd.concat([pd.read_csv(z.open("New Archive/INPUT_DATA/"+k+".csv")) for k in ("OBS_HR","OBS_JP")])
    periods = EVENT_YEARS["ES"]
    cells = [c for role in ("stop","live") for c in EVENT_CELLS["ES_"+role]]
    birds = set.intersection(*[{r[0] for r in event_records(cache,"ES",cell,periods[0],"eBird")} for cell in cells])
    links = links[links.animalSp.str.lower().isin(birds) & links["total.int"].gt(0)]
    foods = {s:sorted(set(g.plantSp.str.lower())) for s,g in links.groupby("animalSp")}
    lists = {(c,y):set(json.loads((cache/"flora"/("_".join(map(str,(*c,*y)))+".json")).read_bytes()))
             for c in cells for y in periods}
    m = min(map(len,lists.values()))
    levels = {}
    for role in ("stop","live"):
        levels[role] = {}
        for y,label in zip(periods,("pre","early","late")):
            vals = []
            for c in EVENT_CELLS["ES_"+role]:
                flora = lists[c,y]
                fractions = [len(flora.intersection(plants))/len(plants) for plants in foods.values()]
                raw = float(np.mean(fractions))
                vals.append(dict(inventory_species=len(flora),observed_food_species=sorted(flora.intersection(
                    set().union(*foods.values()))),raw=raw,equal_size=raw*m/len(flora)))
            levels[role][label] = dict(cells=vals,**{k:float(np.mean([v[k] for v in vals])) for k in ("raw","equal_size")})
    def change(phase,metric):
        return ((levels["stop"][phase][metric]-levels["stop"]["pre"][metric])
                -(levels["live"][phase][metric]-levels["live"]["pre"][metric]))
    counts = [{"bird":bird,"plant":plant,"observations":int(n)} for (bird,plant),n in
              links.groupby(["animalSp","plantSp"])["total.int"].sum().items()]
    return dict(baseline_birds=len(birds),food_by_bird=foods,direct_counts=counts,food_plants=len(set().union(*foods.values())),
                direct_feeding_observations=int(links["total.int"].sum()),equal_inventory_size=m,levels=levels,
                contrast={ph:{k:change(ph,k) for k in ("raw","equal_size")} for ph in ("early","late")})


def run(work):
    cells = bbs.read("bbs_cell_incidences.json.gz")
    detection = {(tuple(r["cell"]),r["year"]):bbs.presence(r)["low"] for r in cells["rows"]}
    frame,_ = bbs.joined()
    frame = bbs.complete(frame,["flora","bbs_low",*bbs.REACH,*bbs.PLANT_EFFORT])
    assert len(frame)==89*3
    path = work/"bbs_replication"/"avonet_official.xlsx"
    assert hashlib.sha256(path.read_bytes()).hexdigest()==cells["trait_sha256"]
    av = pd.read_excel(path,sheet_name="AVONET1_BirdLife",usecols=["Species1","Trophic.Niche"])
    niches = av.set_index("Species1")["Trophic.Niche"].to_dict()
    out = dict(guild=guild_fit(frame,detection,niches))
    diet_path = work/"bbs_replication"/"AvianDietDatabase_48c75a5.txt"
    assert hashlib.sha256(diet_path.read_bytes()).hexdigest()==DIET_SHA
    all_diet = pd.read_csv(diet_path,sep="\t",encoding="latin1",low_memory=False)
    diet = all_diet[all_diet.Prey_Kingdom.eq("Plantae") & all_diet.Prey_Part.fillna("").str.contains(r"\b(?:seed|fruit)\b")
                    & all_diet.Fraction_Diet.gt(0) & all_diet.Prey_Genus.fillna("").str.fullmatch("[A-Z][a-z]+")].copy()
    eligible = {c for e in frame.edge for c in e}
    plots,header = plants(work/"splot.zip",eligible)
    geo = frame[frame.year==2023]
    geo = geo[geo.edge.map(lambda e:all(c in plots for c in e))]
    cells_used = {c for e in geo.edge for c in e}
    known_plants = {g for c in cells_used for g in plots[c]}
    birds = {s for c in cells_used for y in bbs.YEARS for s in detection[c,y]}
    linked = diet[diet.Scientific_Name.isin(birds)&diet.Prey_Genus.isin(known_plants)]
    food = {s:sorted(set(v.Prey_Genus)) for s,v in linked.groupby("Scientific_Name")}
    species = sorted(food)
    edges = geo.edge.to_list()
    x = np.array([[np.mean([plots[a].get(g,0)*plots[b].get(g,0) for g in food[s]])
                   for a,b in edges] for s in species])
    y = np.array([[np.mean([detection[a,yr].get(s,0)*detection[b,yr].get(s,0) for yr in bbs.YEARS])
                   for a,b in edges] for s in species])
    block_ids=pd.factorize(geo.block)[0]
    sites=header[header.cell.isin(cells_used)]
    larval = all_diet[all_diet.Scientific_Name.isin(birds) & all_diet.Prey_Order.str.lower().eq("lepidoptera")
                      & all_diet.Fraction_Diet.gt(0) & all_diet.Prey_Stage.fillna("").str.lower().isin(["larva","larvae"])]
    out["documented_food"] = dict(boundaries=len(edges),cells=len(cells_used),blocks=int(len(np.unique(block_ids))),
        eligible_plots=len(sites),plot_years=[int(sites.year.min()),int(sites.year.max())],
        low_hwi_species_detected=len(birds),species_with_food=len(species),diet_records=len(linked),
        food_genera=int(linked.Prey_Genus.nunique()),links=int(linked[["Scientific_Name","Prey_Genus"]].drop_duplicates().shape[0]),
        published_sources=int(linked.Source.nunique()),food_guilds=pd.Series([niches[s] for s in species]).value_counts().to_dict(),
        association=food_association(x,y,block_ids,np.array([niches[s] for s in species])),
        exposure_quartiles=np.quantile(x,[.25,.5,.75]).tolist(),
        larval_lepidoptera=dict(recorded_bird_species=int(larval.Scientific_Name.nunique()),
                                feeding_rows=len(larval),species_also_linked_to_plants=sorted(set(species)&set(larval.Scientific_Name))),
        food_by_bird=food)
    out["spain"] = spanish_event(work/"timed_cessation")
    out["inputs"] = dict(diet_url=DIET_URL,diet_sha256=DIET_SHA,frugint_record="https://zenodo.org/records/18016801",
                         frugint_md5="c7aa8540b63447d39f7012d5096d207a",splot_sha256=hashlib.sha256((work/"splot.zip").read_bytes()).hexdigest(),
                         avonet_sha256=cells["trait_sha256"])
    (bbs.DOCS/"bird_food_results.json").write_text(json.dumps(out,indent=2,allow_nan=False),encoding="utf8")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work",type=Path)
    with threadpool_limits(limits=1):
        run(parser.parse_args().work)
