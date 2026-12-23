"""Audit raw survey coverage and the state rail classification at the wooded Victorian reaches."""
import json
from collections import Counter
from pathlib import Path

import pandas as pd
import requests
from pyproj import Transformer, Geod
from shapely.geometry import Point
from shapely.ops import transform, substring, unary_union

from analyze_hwi_directional_sites import cover_class,transects
from bird_first_direction import DOC,save
from hwi_directional_sources import sample_cover
from verify_post_canopy_cover import observation_year

CACHE=Path("../birdfirst")
VIC="https://services-ap1.arcgis.com/P744lA0wf4LlBZ84/ArcGIS/rest/services/Vicmap_Transport/FeatureServer/3/query"
ALA="https://biocache-ws.ala.org.au/ws/occurrences/search"


def main():
    trans=json.loads((DOC/"bird_first_au_grid_landscape_1.json").read_bytes())["transitions"]
    src=pd.read_pickle(CACHE/"au_tracks.pkl")
    to=Transformer.from_crs(4326,32755,always_xy=True)
    inv=Transformer.from_crs(32755,4326,always_xy=True)
    arms=[];candidates=[]
    for row in trans:
        geom,=[line for name,state,line in src if name==row["route"] and state=="former"]
        line=transform(to.transform,geom);ctr=Point(to.transform(*row["center"]))
        pos=line.project(ctr)
        start=round((pos-250)/500)*500
        cuts=transects(dict(lo=start,hi=start+500),line)
        assert Point(cuts[2][0]).distance(ctr)<1
        arms.append(substring(line,start,start+500))
        candidates.append([[tuple(round(k,7) for k in inv.transform(*xy)) for xy in c] for c in cuts])
    x,y=trans[0]["center"]
    geom=unary_union(arms)
    bird={}
    keys={(year,*p) for year in range(2017,2025) for cuts in candidates for cut in cuts for p in cut}
    vals,_=sample_cover(keys,CACHE,geographic=True)
    points=sorted({p for cuts in candidates for cut in cuts for p in cut})
    vals.update({(2025,*p):v for p,v in observation_year(points).items()})
    for year in (2022,2023,2024,2025):
        states=[cover_class(c,vals,year)[0] for c in candidates]
        params={"q":"class:Aves","lat":y,"lon":x,"radius":4,
                "fq":f"occurrence_date:[{year}-09-01T00:00:00Z TO {year}-10-08T23:59:59Z]",
                "pageSize":100,"facets":"data_resource"}
        path=CACHE/f"vic_ala_{year}.json"
        if path.exists():d=json.loads(path.read_bytes())
        else:
            rows=[]
            for offset in range(0,100000,100):
                response=requests.get(ALA,params=dict(params,start=offset),timeout=60);response.raise_for_status()
                page=response.json();rows.extend(page["occurrences"])
                if len(rows)>=page["totalRecords"]:break
            if len(rows)!=page["totalRecords"] or len({r["uuid"] for r in rows})!=len(rows):raise ValueError("Incomplete ALA search")
            d={"occurrences":rows,"total":page["totalRecords"]};path.write_text(json.dumps(d),encoding="utf8")
        coords={}
        for r in d["occurrences"]:
            if r.get("decimalLongitude") is None or r.get("decimalLatitude") is None:continue
            pt=(r["decimalLongitude"],r["decimalLatitude"])
            coords[pt]=geom.distance(Point(to.transform(*pt)))
        near=[p for p,v in coords.items() if v<=1000]
        bird[year]=dict(cover=states,records=d["total"],datasets=Counter(r["dataResourceName"] for r in d["occurrences"]),
              positions=len(coords),positions_within_1km=len(near),
              nearest_m=round(min(coords.values())) if coords else None)
    opened=next(v for v in json.loads((DOC/"bird_first_au_landscape.json").read_bytes())["windows"]
                if v["year"]==2024 and v["status"]=="open_former" and v["cell"]==trans[0]["cell"])
    info={}
    for kind,(lon,lat) in (("closed",trans[0]["center"]),("open",opened["center"])):
        rsp=requests.get(VIC,params=dict(f="json",where="1=1",geometry=f"{lon},{lat}",geometryType="esriGeometryPoint",
            inSR=4326,distance=100,units="esriSRUnit_Meter",returnGeometry="false",outFields="ufi,feature_type_code,tourist_type,create_date_ufi"),timeout=45)
        rsp.raise_for_status()
        info[kind]=[f["attributes"] for f in rsp.json()["features"]]
        assert info[kind] and all(r["feature_type_code"]=="rail_dismantled" for r in info[kind])
    metres=Geod(ellps="WGS84").inv(*trans[0]["center"],*trans[1]["center"])[2]
    save(DOC/"bird_first_victoria_check.json",dict(cell=trans[0]["cell"],center_separation_m=round(metres,1),state_rail=info,records_by_year=bird))
    print(bird,flush=True)


if __name__=="__main__":main()
