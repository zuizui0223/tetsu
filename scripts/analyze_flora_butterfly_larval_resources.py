"""Add the explicitly staged larval fraction to the common plant/bird/butterfly panel."""
import argparse
import gzip
import json
from pathlib import Path

import numpy as np
from analyze_plant_bird_butterfly import DOCS, edge_key, join_panel, jackknife, slopes


def run(cache):
    rows=json.loads(gzip.decompress((DOCS/"plant_bird_bridge_inputs.json.gz").read_bytes()))["rows"]
    aux_rows=json.loads(gzip.decompress((DOCS/"plant_bird_butterfly_inputs.json.gz").read_bytes()))["rows"]
    aux={(r["year"],edge_key(r)):r for r in aux_rows}
    x,y,block,year,support,fields,z=join_panel(rows,aux,"butterfly")
    complete=set.intersection(*({edge_key(r) for r in aux_rows if r["year"]==yr and r["butterfly"] is not None} for yr in (2023,2024,2025)))
    order=[(yr,k) for yr in sorted(set(year)) for k in sorted(complete)]
    assert len(order)==len(x) and [t for t,k in order]==year.tolist()
    for i,key in enumerate(order):
        np.testing.assert_allclose(z[i],[aux[key]["butterfly"][f] for f in fields])
    prey={}
    for c in {c for k in complete for c in k}:
        prey[c]=[json.loads((cache/f"{c[0]}_{c[1]}_{s}.json").read_bytes())["total"] for s in ("larvae","all")]
        assert prey[c][1]>=20
    fractions=np.array([min(prey[c][0]/prey[c][1] for c in k) for yr,k in order])
    counts=np.array([[np.log1p(prey[c][1]) for c in k] for _,k in order])
    butterfly=fields.index("similarity")
    nuisance=np.column_stack((x[:,:-1],np.delete(z,butterfly,axis=1),counts.mean(axis=1),np.abs(np.diff(counts,axis=1))))
    focal=np.column_stack((x[:,-1],z[:,butterfly],fractions))
    unit=np.ptp(np.quantile(focal,[.25,.75],axis=0),axis=0)
    def fit(mask):
        out=slopes(nuisance[mask],focal[mask],y[mask],block[mask],year[mask])*unit[:,None]
        return dict(zip(("flora","butterfly","larval_records"),out))
    n,effects=jackknife(block,year,fit)
    return dict(support=support,informative_blocks=n,iqrs=unit.tolist(),outcome_order=["low","high","low_minus_high"],
                larval_period="pooled 2023-25 for each cell",effects=effects)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("cache",type=Path)
    p.add_argument("out",type=Path)
    args=p.parse_args()
    args.out.write_text(json.dumps(run(args.cache),indent=2),encoding="utf8")
