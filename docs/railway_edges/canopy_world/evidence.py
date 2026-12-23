"""Freeze route geometry, annual transect classifications and the pre-outcome matching covariates."""
import gzip,hashlib,json,zipfile
from collections import Counter
from itertools import groupby
from routes import HERE,WORK,CACHE
from exposure import summarize

def grid(folder,key):
    data=json.loads(next((WORK/folder).glob("*.json")).read_bytes())[key]["200000"]
    return {(r["source_equal_area_grid_ix"],r["source_equal_area_grid_iy"]):r for r in data}

def main():
    trees=grid("macro_tree_dec","source_global_100km_200km_tree_consensus")
    land=grid("macro_road_dec","source_global_GRIP4_road_density_by_grid")
    summary={};exposures=[]
    files=sorted([*CACHE.glob("*.geojson"),*CACHE.glob("*_esri.json"),*CACHE.glob("*_glc.json"),CACHE/"NZ_stratford_tunnels.json",CACHE/"ZA_fire_polygon.json"])
    with zipfile.ZipFile(HERE/"satellite_inputs.zip","w",zipfile.ZIP_DEFLATED,compresslevel=9) as z:
        for p in files:
            z.write(p,p.name)
            if p.suffix==".geojson" or p.name.endswith(("tunnels.json","polygon.json")):continue
            d=json.loads(p.read_bytes());exp=summarize(d)
            if exp:exposures.append(exp)
            if d["product"]!="esri":continue
            r=d["classes"];base=[i for i,s in enumerate(r) if s[0][0]==s[1][0]=="O"]
            years={}
            for j in range(2,len(d["years"])-1):
                indices=[d["positions"][i][0] for i in base if r[i][j][0]==r[i][j+1][0]=="F"]
                runs=[list(v) for _,v in groupby(enumerate(indices),lambda a:a[1]-a[0])]
                longest=max(runs,key=len,default=[])
                years[d["years"][j]]=dict(tree=len(indices),still_open=sum(r[i][j][0]==r[i][j+1][0]=="O" for i in base),
                         run_start=longest[0][1] if longest else None,run_length=len(longest))
            env=[]
            for c in map(tuple,d["pair"]):
                env.append(dict(cell=c,tree_share_total=trees[c]["source_tree_consensus_area_m2"]/4e10,
                             land_share=land[c]["source_GRIP4_land_fraction_of_cell"]))
            summary[d["key"]]=dict(stop=d["stop"],n=d["n"],km_by_cell=d["cell_km"],env=env,
                                  baseline_open_centres=len(base),transitions=years)
    (HERE/"screen.json").write_text(json.dumps(summary,indent=1))
    (HERE/"exposures.json").write_text(json.dumps(exposures,indent=1))

if __name__=="__main__":main()
