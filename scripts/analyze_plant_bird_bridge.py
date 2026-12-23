"""Spatial associations and held-out transfer for the common plant–bird boundary sample."""
import gzip
import hashlib
import json
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.stats import t
from threadpoolctl import threadpool_limits

DOCS = Path(__file__).resolve().parents[1] / "docs" / "railway_edges"
PREDICTORS = ("height_similarity", "plant_jaccard")
TARGETS = ("low", "high", "low_minus_high")
MODELS = {"base": (), "height": (0,), "flora": (1,), "both": (0,1)}
COMPARISONS = {"height_vs_base": ("base","height"), "flora_vs_base": ("base","flora"),
               "height_given_flora": ("flora","both"), "flora_given_height": ("height","both")}


def edge_key(row):
    return tuple(map(tuple,row["edge"]))


def panel(rows, half):
    eligible = [r for r in rows if half is None or all(v is not None for v in r["disjoint"])]
    keys = set.intersection(*({edge_key(r) for r in eligible if r["year"]==yr} for yr in (2023,2024,2025)))
    rows = [r for r in eligible if edge_key(r) in keys]
    rows.sort(key=lambda r:(r["year"],edge_key(r)))
    assert len(rows)==3*len(keys)
    blocks = sorted({tuple(r["block"]) for r in rows})
    cells_by_block = {}
    matrix, targets, groups, years = [], [], [], []
    for r in rows:
        g = blocks.index(tuple(r["block"]))
        for cell in edge_key(r):
            assert cells_by_block.setdefault(cell,g)==g, "Endpoint would leak across validation folds"
        v = r["full"] if half is None else r["disjoint"][half]
        features = r["context"].copy()
        features.update({k:x for k,x in v.items() if k not in ("high","low")})
        fields = sorted(k for k in features if k not in PREDICTORS)
        if matrix:
            assert fields==previous_fields
        previous_fields = fields
        matrix.append([features[k] for k in [*fields,*PREDICTORS]])
        targets.append([v["low"],v["high"],v["low"]-v["high"]])
        groups.append(g)
        years.append(r["year"])
    x,y = np.array(matrix),np.array(targets)
    assert np.isfinite(x).all() and np.isfinite(y).all()
    qa = dict(pairs=len(keys),cells=len(cells_by_block),blocks=len(blocks),
              continents=dict(Counter(r["block"][0] for r in rows if r["year"]==2023)),
              base_fields=fields)
    return x,y,np.array(groups),np.array(years),qa


def partitions(block,year):
    return np.unique(np.column_stack((block,year)),axis=0,return_inverse=True,return_counts=True)[1:]


def within_fit(x,y,block,year,terms):
    index,count = partitions(block,year)
    keep = count[index]>1
    xx = x[:,terms].copy()
    yy = y.copy()
    for i in np.unique(index):
        ids = index==i
        xx[ids] -= xx[ids].mean(axis=0)
        yy[ids] -= yy[ids].mean(axis=0)
    weight = (1/np.sqrt(count[index][keep]))[:,None]
    xx = xx[keep]*weight
    yy = yy[keep]*weight
    norm = np.linalg.norm(xx,axis=0)
    norm[norm<1e-10] = 1.
    xx /= norm
    # Partial-regression slopes remain identified when nuisance columns are collinear.
    focal = terms.index(x.shape[1]-2) if x.shape[1]-2 in terms else len(terms)-1
    controls,focus = xx[:,:focal],xx[:,focal:]
    joint = np.column_stack((focus, yy))
    residual = joint-controls@np.linalg.lstsq(controls,joint,rcond=1e-9)[0]
    xf,yf = residual[:,:focus.shape[1]],residual[:,focus.shape[1]:]
    if np.linalg.matrix_rank(xf,tol=1e-8)!=focus.shape[1]:
        raise ValueError("Unidentified plant slope")
    return np.linalg.lstsq(xf,yf,rcond=1e-9)[0]/norm[focal:,None]


def associations(x,y,block,year,iqr):
    sizes = Counter(block[year==2023])
    varying = sorted(g for g,n in sizes.items() if n>1)
    result = {"informative_blocks":len(varying),"models":{}}
    for model,add in MODELS.items():
        if not add:
            continue
        terms = list(range(x.shape[1]-2))+[x.shape[1]-2+i for i in add]
        effect = within_fit(x,y,block,year,terms)*iqr[list(add),None]
        loo = []
        for g in varying:
            keep = block!=g
            loo.append(within_fit(x[keep],y[keep],block[keep],year[keep],terms)*iqr[list(add),None])
        samples = np.array(loo)
        se = np.sqrt((len(loo)-1)*np.mean((samples-samples.mean(axis=0))**2,axis=0))
        spread = t.ppf(.975,len(loo)-1)*se
        result["models"][model] = {PREDICTORS[i]:{name:dict(estimate=effect[j,k],
                     interval=[effect[j,k]-spread[j,k],effect[j,k]+spread[j,k]])
                     for k,name in enumerate(TARGETS)} for j,i in enumerate(add)}
    return result


def ridge_predict(x,y,block,year,test):
    idx,counts = partitions(block,year)
    w = 1/counts[idx]
    w /= w.sum()
    mu = w@x
    sd = np.sqrt(w@((x-mu)**2))
    nonconstant = sd>1e-9
    z = (x[:,nonconstant]-mu[nonconstant])/sd[nonconstant]
    ybar = w@y
    coef = np.linalg.solve((z.T*w)@z+.1*np.eye(z.shape[1]),(z.T*w)@(y-ybar))
    return ybar+(test[:,nonconstant]-mu[nonconstant])/sd[nonconstant]@coef


def prediction(x,y,block,year):
    blocks = np.unique(block)
    boot = np.random.default_rng(20261202).integers(len(blocks),size=(3999,len(blocks)))
    out = {}
    for scheme in ("spatial","forward_2025"):
        by_model = {}
        for model,add in MODELS.items():
            features = x[:,list(range(x.shape[1]-2))+[x.shape[1]-2+i for i in add]]
            losses = []
            for g in blocks:
                if scheme=="forward_2025":
                    train = (block!=g)&(year<2025)
                    test = (block==g)&(year==2025)
                    pred = ridge_predict(features[train],y[train],block[train],year[train],features[test])
                    losses.append(((pred-y[test])**2).mean(axis=0))
                else:
                    annual = []
                    for yr in np.unique(year):
                        train = (block!=g)&(year==yr)
                        test = (block==g)&(year==yr)
                        pred = ridge_predict(features[train],y[train],block[train],year[train],features[test])
                        annual.append(((pred-y[test])**2).mean(axis=0))
                    losses.append(np.mean(annual,axis=0))
            by_model[model] = np.array(losses)
        out[scheme] = {"mean_squared_error":{m:dict(zip(TARGETS,v.mean(axis=0))) for m,v in by_model.items()},"comparisons":{}}
        for label,(base,new) in COMPARISONS.items():
            old,current = by_model[base],by_model[new]
            gain = 100*(old-current).mean(axis=0)/old.mean(axis=0)
            draws = 100*(old-current)[boot].mean(axis=1)/old[boot].mean(axis=1)
            band = np.quantile(draws,[.025,.975],axis=0)
            out[scheme]["comparisons"][label] = {name:dict(percent=gain[i],range=band[:,i].tolist(),
                  positive_blocks=int((old[:,i]>current[:,i]).sum())) for i,name in enumerate(TARGETS)}
    return out


def main():
    src = DOCS/"plant_bird_bridge_inputs.json.gz"
    rows = json.loads(gzip.decompress(src.read_bytes()))["rows"]
    out = {"input_sha256":hashlib.sha256(src.read_bytes()).hexdigest(),"panels":{}}
    for name,half in (("full",None),("plants0_birds1",0),("plants1_birds0",1)):
        x,y,b,year,qa = panel(rows,half)
        if half is None:
            quartiles = np.quantile(x[:,-2:],[.25,.75],axis=0)
            iqr = quartiles[1]-quartiles[0]
            out["predictor_quartiles"] = {key:quartiles[:,i].tolist() for i,key in enumerate(PREDICTORS)}
        assert qa["pairs"]>=100 and qa["blocks"]>=20
        a = associations(x,y,b,year,iqr)
        assert a["informative_blocks"]>=20
        out["panels"][name] = dict(support=qa,associations=a,prediction=prediction(x,y,b,year))
    (DOCS/"plant_bird_bridge_results.json").write_text(json.dumps(out,indent=2,allow_nan=False),encoding="utf8")


if __name__=="__main__":
    with threadpool_limits(limits=1):
        main()
