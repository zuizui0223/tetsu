"""Reproduce the exploratory BBS habitat-density and migration contrasts.

Pass the AVONET BirdLife CSV mirrored by BrentPease1/alan, data/traits/avonet.csv.
The input Git blob SHA is checked before analysis. Original trait source:
Tobias et al. (2022), doi:10.1111/ele.13898.
No raw bird occurrence download is performed.
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import t
from threadpoolctl import threadpool_limits
from analyze_bbs_rail_validation import read, presence, similarity, key, complete, estimate
from build_bbs_rail_validation import DOCS, CONTEXT, CROSS

TRAIT_BLOB = "e210b459a740800551a6b4fa2f79c48f4ab98018"


def traits(path):
    b = path.read_bytes()
    assert hashlib.sha1(f"blob {len(b)}\0".encode()+b).hexdigest() == TRAIT_BLOB
    av = pd.read_csv(path, usecols=["Species1", "Hand-Wing.Index", "Habitat.Density",
                                   "Migration"]).set_index("Species1", verify_integrity=True)
    return av


def contrast(d, target):
    z = estimate(d, CONTEXT, CROSS, [target])
    return None if z is None else float(z[0,0]-z[1,0])


def interval(value, samples):
    if value is None or len(samples)<3 or any(v is None for v in samples):
        return None
    s = np.asarray(samples)
    se = np.sqrt((len(s)-1)*np.mean((s-s.mean())**2))
    margin = t.ppf(.975, len(s)-1)*se
    return [value, value-margin, value+margin]


def panel(d, targets):
    one = d[d.year.eq(2023)]
    sizes = one.groupby("block").size()
    blocks = [b for b,n in sizes.items() if n>1]
    varying = [int((one.groupby("block")[k].nunique()>1).sum()) for k in CROSS]
    out = dict(pairs=len(one), blocks=len(sizes), informative_blocks=len(blocks),
               varying_crossing_blocks=varying)
    if len(one)<20 or len(blocks)<5 or min(varying)<2:
        return dict(support=out, status="insufficient support")
    full, loo = {}, {}
    for target in targets:
        full[target] = contrast(d, target)
        loo[target] = [contrast(d[d.block.map(lambda x:x!=b)],target) for b in blocks]
    ret = dict(support=out, estimates={k:interval(full[k],loo[k]) for k in targets})
    if "standardized" in targets:
        a,b = full["all"],full["standardized"]
        ret["standardized_minus_all"] = interval(
            None if a is None or b is None else b-a,
            [None if x is None or y is None else y-x
             for x,y in zip(loo["all"],loo["standardized"])])
    return ret


def run(path):
    av = traits(path)
    cells = read("bbs_cell_incidences.json.gz")["rows"]
    for guild in ("low","high"):
        spp = sorted({s for r in cells for s in r[guild]})
        a = av.loc[spp]
        assert a[["Habitat.Density","Migration"]].isin([1,2,3]).all().all()
        assert (a["Hand-Wing.Index"].lt(21)==(guild=="low")).all()
    masks = {"all":set(av.index)}
    for col,name in (("Habitat.Density","density"),("Migration","migration")):
        for i in (1,2,3):
            masks[name+str(i)] = set(av.index[av[col].eq(i)])
    for i in (1,2,3):
        for j in (1,2,3):
            masks[f"joint{i}{j}"] = masks[f"density{i}"] & masks[f"migration{j}"]
    detection = {(tuple(r["cell"]),r["year"]):presence(r) for r in cells}
    rows = []
    for r in read("bbs_landscape_frame.json.gz")["rows"]:
        e,y = key(r["edge"]),r["year"]
        if not all((c,y) in detection for c in e):
            continue
        row = dict(r,edge=e,block=tuple(r["block"]))
        for name,mask in masks.items():
            nmin = 0 if name=="all" else 2
            for guild in ("low","high"):
                sides = [{s:p for s,p in detection[c,y][guild].items() if s in mask}
                         for c in e]
                row[f"{name}_{guild}"] = (similarity(*sides)
                                          if min(map(len,sides))>=nmin else None)
            a,b = row[name+"_low"],row[name+"_high"]
            row[name] = None if a is None or b is None else a-b
        rows.append(row)
    d = pd.DataFrame(rows)
    result = dict(primary=panel(complete(d,["all"]),["all"]),
                  strata={},standardization={})
    assert result["primary"]["support"]["pairs"]==182
    assert abs(result["primary"]["estimates"]["all"][0]-.0326489894252)<1e-9
    for f in masks:
        if f=="all": continue
        result["strata"][f] = panel(complete(d,[f]),["all",f,f+"_low",f+"_high"])
    for name in ("density","migration","joint"):
        fields = [f for f in masks if f.startswith(name)]
        p = complete(d,fields)
        p["standardized"] = p[fields].mean(axis=1)
        result["standardization"][name] = panel(p,["all",*fields,"standardized"])
    # JavaScript results use a finite-order t-quantile approximation; exact scipy
    # t intervals can differ slightly. Check support and all point estimates.
    prior = json.loads((DOCS/"bbs_hwi_habitat_strata_results.json").read_text())
    def check(a,b):
        for k in ("pairs","blocks","informative_blocks","varying_crossing_blocks"):
            assert a["support"][k]==b["support"][k], k
        assert a.get("status")==b.get("status")
        for k,v in a.get("estimates",{}).items():
            w=b["estimates"][k]
            if v is None: assert w is None
            else: np.testing.assert_allclose(v[0],w[0],atol=1e-8,rtol=0)
    check(result["primary"],prior["primary"])
    for k in ("strata","standardization"):
        for f,p in result[k].items():
            check(p,prior[k][f])
    print(json.dumps(result,indent=2,allow_nan=False))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("avonet_csv",type=Path)
    with threadpool_limits(limits=1):
        run(p.parse_args().avonet_csv)
