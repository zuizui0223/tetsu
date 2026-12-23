"""Evaluate the federal rail centrelines against original park point counts and documented freight use."""
from pathlib import Path
from collections import Counter,defaultdict
import json

import pandas as pd
import requests
from shapely.geometry import shape,Point,box

from bird_first_direction import DOC,groups_and_aliases,save,make_indices,subset
from bird_first_railways import merge_lines
from hwi_directional_geometry import geometry_pairs,nearest
from hwi_transfer_frames import project_sites,track_index
from check_hwi_transfer import sample,measure

FRA="https://services.arcgis.com/xOi1kZaI0eWDREZv/arcgis/rest/services/NTAD_North_American_Rail_Network_Lines/FeatureServer/0/query"


def run(cache,tiles):
    visits=pd.read_pickle(cache/"us_events.pkl")
    groups,aliases=groups_and_aliases(Path("../bbs_replication/avonet_official.xlsx"))
    folder=cache/"fra";folder.mkdir(exist_ok=True)
    state_index=make_indices(cache,"us")[0]
    result=[];stage=Counter();tags={}
    for park,frame in visits.groupby("UnitCode"):
        path=folder/(park+".json")
        if not path.exists():
            env=[frame.lon.min()-.018,frame.lat.min()-.018,frame.lon.max()+.018,frame.lat.max()+.018]
            query=dict(f="geojson",where="1=1",geometryType="esriGeometryEnvelope",geometry=",".join(map(str,env)),
                       inSR=4326,outSR=4326,outFields="OBJECTID,FRAARCID,RROWNER1,SUBDIV,BRANCH,NET,YARDNAME,TRACKS,PASSNGR",
                       returnGeometry="true",resultRecordCount=2000)
            response=requests.get(FRA,params=query,timeout=60);response.raise_for_status();path.write_bytes(response.content)
        raw=json.loads(path.read_bytes())
        if raw.get("properties",{}).get("exceededTransferLimit"):raise ValueError("Truncated FRA response")
        lines=defaultdict(list)
        for row in raw["features"]:
            p=row["properties"];g=shape(row["geometry"])
            state="active" if p["NET"]=="M" else "former" if p["NET"]=="A" else "unclassified"
            name=f'{p["RROWNER1"]} {p["SUBDIV"]}'
            lines[name,state].extend(g.geoms if g.geom_type=="MultiLineString" else [g])
        f=project_sites(frame[frame.complete],32618);src=track_index(merge_lines(lines),32618)
        candidates,n=geometry_pairs(f,src,src)
        stage["assigned_visits"]+=n
        stage["geometry"]+=len(candidates)
        # National Park Service documents operation of the Harrisburg freight line in the study period.
        cand=[r for r in candidates if park=="VAFO" and r["route"]=="NS HARRISBURG LINE" and r["status"]=="active"]
        matched,funnel,meta=sample(cand,f,src,32618,tiles)
        stage.update(funnel);tags.update(meta)
        f["species"]=[[aliases.get(sp,sp) for sp in seen] for seen in f.species]
        for r in measure(matched,f,groups):
            reference=subset(state_index,box(frame.lon.min()-.025,frame.lat.min()-.025,
                                             frame.lon.max()+.025,frame.lat.max()+.025),32618)
            checks=[]
            for visit in f.set_index("eventID").loc[r["events"]].itertuples():
                point=Point(visit.x,visit.y);k=reference[2].nearest(point)
                checks.append(dict(nearest_route=reference[1][k][0],nearest_status=reference[1][k][1],
                                   distance_m=round(point.distance(reference[0][k])),unambiguous=nearest(point,reference) is not None))
            r["state_map_check"]=checks
            r["passes_state_active_assignment"]=all(x["nearest_status"]=="active" and x["unambiguous"] for x in checks)
            r["park"]=park
            result.append(r)
    save(DOC/"bird_first_us_federal.json",dict(selection=stage,tiles=tags,rows=result))
    print(stage,[(r["year"],r.get("difference")) for r in result])


if __name__=="__main__":run(Path("../birdfirst"),Path("../directional_hwi"))
