"""Swiss annual counts, assigned only when both operating points lie on a sampled line."""
import calendar,json
import numpy as np
import pandas as pd
import shapely as sh
from pyproj import Transformer
from measure_bird_curve_terrain import get,cache,docs
def run():
    u="https://data.sbb.ch/api/explore/v2.1/catalog/datasets/zugzahlen/exports/json"
    path=cache/"sbb_annual.json"
    if not path.exists():
        path.write_bytes(get(u,{"select":"pid_abschnitt,jahr,in_richtung,geschaeftscode,anzahl_zuege,verbindung"}).content)
    d=pd.read_json(path)
    d=d[d.jahr.astype(str).str[:4].isin(["2023","2024","2025"])].copy()
    assert len(d)>0
    cols=["pid_abschnitt","jahr","in_richtung","geschaeftscode"]
    ambiguous=d.loc[d.duplicated(cols,keep=False),"pid_abschnitt"].unique()
    d=d[~d.pid_abschnitt.isin(ambiguous)].copy()
    totals=d.groupby(cols[:2]).anzahl_zuege.sum(min_count=1)
    coords=np.load(cache/"shape_samples.npz")["coords"][:,4,0]
    w=pd.read_parquet(cache/"shape_windows.parquet")
    geo=d.drop_duplicates("pid_abschnitt").set_index("pid_abschnitt").verbindung
    matches=[]
    for i in np.where((coords[:,0]>5.7)&(coords[:,0]<10.7)&(coords[:,1]>45.7)&(coords[:,1]<47.9)&(w.state=="active"))[0]:
        r=w.iloc[i];line=sh.from_wkb(r.wkb);tr=Transformer.from_crs(4326,r.zone,always_xy=True)
        vals=[]
        for sid,feature in geo.items():
            if not feature:continue
            xy=np.array(feature["geometry"]["coordinates"])
            if xy.shape!=(2,2) or np.linalg.norm(xy[0]-coords[i])>.08:continue
            pts=sh.points(*tr.transform(*xy.T))
            if sh.distance(pts,line).max()>80 or sh.distance(*pts)<400:continue
            a=totals.loc[sid].dropna()
            if len(a):
                vals.append(np.mean([v/(365+calendar.isleap(int(y))) for y,v in a.items()]))
        if vals:matches.append({"edge":int(r.edge),"window":int(i),"daily":float(np.median(vals)),"sections":len(vals)})
    (docs/"bird_curve_swiss_traffic.json").write_text(json.dumps({"years":sorted(map(int,d.jahr.unique())),"records":len(d),"matched":matches},indent=2))
    print(matches)
if __name__=="__main__":run()
