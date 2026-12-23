"""Compare diet identifications, then locate a published bird–butterfly pair on the original food-study geography."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path

import pandas as pd

import analyze_bbs_rail_validation as bbs
from analyze_rail_bird_food import DIET_SHA, plants
from build_plant_bird_butterfly import BASE, FAMILIES, get, query

BIRD = "Cardinalis cardinalis"
PREY = "Papilio polyxenes"
KEY = 1937816


def stage_counts(cache, cell, year):
    path = cache / f"{cell[0]}_{cell[1]}_{year}.json"
    params = query(cell,year)
    params.update(speciesKey=KEY,facet="lifeStage")
    params.pop("facetLimit")
    if not path.is_file():
        res = get(BASE+"/occurrence/search",params)
        assert len(res["facets"])==1 and res["facets"][0]["field"]=="LIFE_STAGE"
        ans = dict(query=params,total=res["count"],stage={r["name"]:r["count"] for r in res["facets"][0]["counts"]},
                   retrieved=datetime.now(timezone.utc).isoformat())
        path.write_text(json.dumps(ans),encoding="utf8")
    ans = json.loads(path.read_bytes())
    assert ans["query"]==params
    assert 0<=ans["stage"].get("Larva",0)<=ans["total"]
    return ans


def run(work):
    food = json.loads((bbs.DOCS/"bird_food_results.json").read_bytes())
    eight = set(food["documented_food"]["food_by_bird"])
    path = work/"bbs_replication"/"AvianDietDatabase_48c75a5.txt"
    assert hashlib.sha256(path.read_bytes()).hexdigest()==DIET_SHA
    diets=pd.read_csv(path,sep="\t",encoding="latin1",low_memory=False)
    larva=diets[diets.Scientific_Name.isin(eight)&diets.Prey_Order.str.lower().eq("lepidoptera")
                &diets.Fraction_Diet.gt(0)&diets.Prey_Stage.fillna("").str.lower().isin(["larva","larvae"])]
    assert set(larva.Scientific_Name)==eight
    resolved=larva.Prey_Family.notna()
    counts=dict(rows=len(larva),sources=int(larva.Source.nunique()),by_family=larva.Prey_Family.fillna("unknown").value_counts().to_dict(),
                by_bird={s:dict(rows=len(v),family_known=int(v.Prey_Family.notna().sum()),
                                butterfly_rows=int(v.Prey_Family.isin(FAMILIES).sum())) for s,v in larva.groupby("Scientific_Name")},
                family_known=int(resolved.sum()),in_butterfly_families=int(larva.Prey_Family.isin(FAMILIES).sum()))
    b= bbs.read("plant_bird_butterfly_inputs.json.gz")
    assert b["families"]==FAMILIES
    receipts={(tuple(r["cell"]),r["year"]):r for r in b["cells"]}
    bf={(bbs.key(r["edge"]),r["year"]):r["butterfly"] for r in b["rows"]}
    frame,_=bbs.joined()
    frame=bbs.complete(frame,["flora","bbs_low",*bbs.REACH,*bbs.PLANT_EFFORT])
    assert len(frame)==89*3
    assert hashlib.sha256((work/"splot.zip").read_bytes()).hexdigest()==food["inputs"]["splot_sha256"]
    plots,_=plants(work/"splot.zip",{c for edge in frame.edge for c in edge})
    all_edges=[e for e in frame.loc[frame.year.eq(2023),"edge"] if all(c in plots for c in e)]
    assert len(all_edges)==food["documented_food"]["boundaries"]
    edges=[e for e in all_edges if all(bf.get((e,yr)) is not None for yr in bbs.YEARS)]
    cells=sorted({c for e in edges for c in e})
    trait_file=work/"timed_cessation"/"LepTraits.csv"
    assert hashlib.sha256(trait_file.read_bytes()).hexdigest()=="6ec35b8a31e96c971aeaa228a48aae9f107c40c33695f0d470aa4382ca6d635b"
    traits=pd.read_csv(trait_file,encoding="utf-8-sig",usecols=["Species","EdgeAffinity"])
    affinity=traits.loc[traits.Species.eq(PREY),"EdgeAffinity"].item()
    bird={(tuple(r["cell"]),r["year"]):r["low"].get(BIRD,0) for r in bbs.read("bbs_cell_incidences.json.gz")["rows"]}
    cache=work/"plant_bird_bridge"/"black_swallowtail_life_stage"
    cache.mkdir(exist_ok=True)
    jobs=[(c,y) for c in cells for y in bbs.YEARS]
    with ThreadPoolExecutor(max_workers=3) as pool:
        stage=dict(zip(jobs,pool.map(lambda cy:stage_counts(cache,*cy),jobs)))
    panel=[]
    for cell,yr in jobs:
        old=json.loads((work/"plant_bird_bridge"/"gbif_butterfly_cells"/f"{cell[0]}_{cell[1]}_{yr}.json").read_bytes())
        assert hashlib.sha256(json.dumps(old["counts"],sort_keys=True).encode()).hexdigest()==receipts[cell,yr]["counts_sha256"]
        old_n=old["counts"].get(str(KEY),0)
        new=stage[cell,yr]
        panel.append(dict(cell=cell,year=yr,original_all_stages=old_n,refreshed_all_stages=new["total"],
                          larva=new["stage"].get("Larva",0),stages=new["stage"],retrieved=new["retrieved"],
                          bird_routes=bird[cell,yr]))
    by_key={(tuple(r["cell"]),r["year"]):r for r in panel}
    def shared(c):
        return bool(c["bird_routes"] and c["larva"])
    years={}
    for yr in bbs.YEARS:
        rows=[r for r in panel if r["year"]==yr]
        years[yr]=dict(cells=len(rows),larva_cells=sum(r["larva"]>0 for r in rows),
                       bird_cells=sum(r["bird_routes"]>0 for r in rows),same_cells=sum(map(shared,rows)),
                       same_both_ends=sum(all(shared(by_key[c,yr]) for c in e) for e in edges))
    repeated=[e for e in edges if all(shared(by_key[c,yr]) for c in e for yr in bbs.YEARS)]
    crossing={r.edge:[int(r.cross_active_normal),int(r.cross_inactive_normal)] for r in frame.itertuples() if r.year==2023}
    out=dict(diet=counts,bird=BIRD,butterfly=PREY,gbif_species_key=KEY,edge_affinity=affinity,original_boundaries=len(all_edges),
             complete_butterfly_boundaries=len(edges),cells=len(cells),years=years,
             total_larval_records=sum(r["larva"] for r in panel),
             original_counts_differ_from_refresh=sum(r["original_all_stages"]!=r["refreshed_all_stages"] for r in panel),
             cells_with_bird_and_larva_all_years=sum(all(shared(by_key[c,yr]) for yr in bbs.YEARS) for c in cells),
             boundaries_with_both_all_years=len(repeated),repeated_boundaries=[
                 dict(edge=e,cross_active=crossing[e][0],cross_inactive=crossing[e][1]) for e in repeated],
             field_source="https://assets.zyrosite.com/AE0Ev23l6espr7y1/1994-04-winter-m5KPrvO1BQfxNLbK.pdf#page=3",
             panel=panel)
    (bbs.DOCS/"larval_butterfly_link.json").write_text(json.dumps(out,indent=2),encoding="utf8")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work",type=Path)
    run(parser.parse_args().work)
