"""Reproduce the exploratory BBS territoriality/HWI analysis.

Input: Tobias et al. 2016 territoriality CSV mirrored at
https://github.com/stephchia/bird-morphology-tda/blob/main/data/raw/Tobias_etal_2016_territoriality.csv
Original source DOI: 10.3389/fevo.2016.00074.
Run: python scripts/analyze_bbs_hwi_territoriality.py <territoriality.csv>
Uses stored BBS route incidence, not native survey records.
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from analyze_bbs_rail_validation import read, presence, similarity, key, complete
from analyze_bbs_hwi_habitat_strata import panel, contrast, interval
from build_bbs_rail_validation import DOCS

BLOB = "e27505c3e9593d0533d1284a6a552206d0234beb"


def run(path):
    raw = path.read_bytes()
    assert hashlib.sha1(f"blob {len(raw)}\0".encode()+raw).hexdigest() == BLOB
    traits = pd.read_csv(path, encoding="utf-8-sig", usecols=[
        "Species", "Territory", "Uncertainty 2"])
    traits["Species"] = traits.Species.str.strip()
    traits["Uncertainty 2"] = traits["Uncertainty 2"].str.strip()
    traits = traits.set_index("Species", verify_integrity=True)
    valid = traits.Territory.isin([1,2,3])
    ab = valid & traits["Uncertainty 2"].isin(["A","B"])
    masks = dict(all=None, matched=set(traits.index[valid]),
        yearround=set(traits.index[valid & traits.Territory.eq(3)]),
        other=set(traits.index[valid & traits.Territory.lt(3)]),
        non=set(traits.index[valid & traits.Territory.eq(1)]),
        seasonal=set(traits.index[valid & traits.Territory.eq(2)]),
        matchedAB=set(traits.index[ab]),
        yearroundAB=set(traits.index[ab & traits.Territory.eq(3)]),
        otherAB=set(traits.index[ab & traits.Territory.lt(3)]))
    cells = read("bbs_cell_incidences.json.gz")["rows"]
    detection = {(tuple(r["cell"]),r["year"]):presence(r) for r in cells}
    rows = []
    for r in read("bbs_landscape_frame.json.gz")["rows"]:
        e,y = key(r["edge"]),r["year"]
        if not all((c,y) in detection for c in e):
            continue
        row = dict(r,edge=e,block=tuple(r["block"]))
        for name, mask in masks.items():
            nmin = 0 if mask is None else 2
            for guild in ("low","high"):
                sides = [{s:p for s,p in detection[c,y][guild].items()
                          if mask is None or s in mask} for c in e]
                row[f"{name}_{guild}"] = (similarity(*sides)
                    if min(map(len,sides))>=nmin else None)
            a,b = row[name+"_low"],row[name+"_high"]
            row[name] = None if a is None or b is None else a-b
        rows.append(row)
    d = pd.DataFrame(rows)

    def evaluate(fields, targets, derived=None, diffs=()):
        sub = complete(d,fields)
        if derived is not None:
            name, terms = derived
            sub[name] = sub[terms].mean(axis=1)
        p = panel(sub, targets)
        if p.get("status") is None:
            groups = [b for b,n in sub[sub.year.eq(2023)].groupby("block").size().items() if n>1]
            p["paired_differences"] = {}
            for a,b in diffs:
                def difference(x):
                    u,v = contrast(x,a),contrast(x,b)
                    return None if u is None or v is None else u-v
                p["paired_differences"][a+"_minus_"+b] = interval(
                    difference(sub), [difference(sub[sub.block.map(lambda x:x!=g)]) for g in groups])
        return p

    result = dict(primary=evaluate(["all"],["all"]),strata={},paired={})
    assert result["primary"]["support"]["pairs"]==182
    assert abs(result["primary"]["estimates"]["all"][0]-.0326489894252)<1e-9
    for f in masks:
        if f=="all": continue
        result["strata"][f] = evaluate([f],["all",f,f+"_low",f+"_high"])
    for suffix in ("","AB"):
        a,b,m = "yearround"+suffix,"other"+suffix,"matched"+suffix
        result["paired"][suffix or "all_quality"] = evaluate(
            [a,b,m,"all"],["all",m,a,b,"std",a+"_low",a+"_high",b+"_low",b+"_high"],
            ("std",[a,b]),[(a,b),("std",m),(m,"all")])
    three = ["non","seasonal","yearround"]
    result["paired"]["three_levels"] = evaluate(
        three+["matched","all"],["all","matched",*three,"std3"],
        ("std3",three),[("std3","matched"),("yearround","seasonal")])
    prior = json.loads((DOCS/"bbs_hwi_territoriality_results.json").read_text())
    def check(a,b):
        assert a["support"]["pairs"]==b["support"]["pairs"]
        assert a.get("status")==b.get("status")
        for k,v in a.get("estimates",{}).items():
            w=b["estimates"][k]
            if v is None: assert w is None
            else: np.testing.assert_allclose(v[0],w[0],atol=1e-8,rtol=0)
    check(result["primary"],prior["primary"])
    for k in ("strata","paired"):
        for f,p in result[k].items():
            check(p,prior[k][f])
    print(json.dumps(result,indent=2,allow_nan=False))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("territory_csv",type=Path)
    with threadpool_limits(limits=1):
        run(p.parse_args().territory_csv)
