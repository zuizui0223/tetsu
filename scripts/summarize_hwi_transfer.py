"""Summarize within-cell effects, overlap of control arms and source evidence."""
import argparse
import itertools
import json
from pathlib import Path

import numpy as np
import pandas as pd

from compare_hwi_stoc_seasons import summarize
from hwi_directional_sources import sha

DOCS=Path(__file__).resolve().parents[1]/"docs"/"railway_edges"


def matching_controls(a,b):
    if a["cell"]!=b["cell"] or a["year"]!=b["year"]:
        return False
    dates=pd.to_datetime(a["dates"]+b["dates"])
    if (dates.max()-dates.min()).days>7:
        return False
    x,y=np.array(a["distance_m"]),np.array(b["distance_m"])
    return bool(max(np.maximum(x/y,y/x))<=1.25 and
                np.max(np.abs(np.array(a["cover"])-np.array(b["cover"])))<=.25)


def run(cache):
    results={}
    for prog in ("au","nz","fi","fr_early","fr"):
        name=f"hwi_transfer_{prog}.json"
        data=json.loads((DOCS/name).read_bytes())
        rows=[r for r in data["rows"] if r.get("difference") is not None]
        values={}
        if rows:
            df=pd.DataFrame(rows)
            df["cell"]=df.cell.map(tuple)
            for arm,g in df.groupby("status"):
                values[arm]=summarize(g,["low","high","difference"])
        comparisons={}
        for a,b in itertools.combinations(("active","open_former","closed_former"),2):
            pairs=list(itertools.product([r for r in rows if r["status"]==a],[r for r in rows if r["status"]==b]))
            same=[(l,r) for l,r in pairs if l["cell"]==r["cell"] and l["year"]==r["year"]]
            final=[(l,r) for l,r in same if matching_controls(l,r)]
            comparisons[a+"_vs_"+b]=dict(same_cell_year_pairs=len(same),
                    matched_pairs=len(final),matched_cells=len({tuple(l["cell"]) for l,_ in final}))
        results[prog]=dict(data=name,sha256=sha(DOCS/name),within=values,between=comparisons)
    service=[]
    for date,stations in [("2020-05-25",("TL","VI")),("2022-06-22",("ÄKI","SRJ")),
                          ("2023-06-21",("ÄKI","SRJ"))]:
        file=cache/f"fi_trains_{date}.json"
        trains=json.loads(file.read_bytes())
        used=[z["trainNumber"] for z in trains if not z["cancelled"] and
              all(any(v["stationShortCode"]==s and v.get("actualTime") and not v.get("cancelled")
                      for v in z["timeTableRows"]) for s in stations)]
        service.append(dict(date=date,stations=stations,actual_at_both=used,sha256=sha(file),
                    url="https://rata.digitraffic.fi/api/v1/trains/"+date))
    sources={n:sha(cache/n) for n in ("fin261130.osm.pbf","fin_species.zip","nz5.zip","epoc.zip",
                                      "AU_nsw.geojson","AU_casino_kyogle.geojson","AU_byron.geojson")}
    output=dict(surveys=results,fintraffic=service,input_sha256=sources,
                australia_queries=json.loads((cache/"australia_queries.json").read_bytes()))
    (DOCS/"hwi_transfer_summary.json").write_text(json.dumps(output,indent=2,allow_nan=False)+"\n",encoding="utf8")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("cache",type=Path)
    run(p.parse_args().cache)
