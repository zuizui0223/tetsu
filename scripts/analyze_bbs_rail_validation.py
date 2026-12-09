"""Estimate independent bird-assemblage contrasts on the frozen 200-km geography."""
import gzip
import hashlib
import json

import numpy as np
import pandas as pd
from scipy.stats import t
from threadpoolctl import threadpool_limits

from build_bbs_rail_validation import CONTEXT, CROSS, DOCS, YEARS
from analyze_plant_bird_bridge import ridge_predict

REACH = ["active_reach", "inactive_reach"]
PLANT_EFFORT = [f"plant_{measure}_{summary}" for measure in ("records","observers","species")
                for summary in ("mean","gap")]


def read(name):
    return json.loads(gzip.decompress((DOCS / name).read_bytes()))


def presence(s):
    n = s["routes"]
    assert n >= 2
    out = {}
    for guild in ("low", "high"):
        gap = {name: n-count for name, count in s[guild].items()}
        assert all(0 <= a < n for a in gap.values())
        out[guild] = {name: 1 - a*(a-1)/(n*(n-1)) for name, a in gap.items()}
    return out


def similarity(a, b):
    shared = sum(v * b.get(k, 0) for k, v in a.items())
    union = sum(a.values()) + sum(b.values()) - shared
    return shared / union if union else None


def key(edge):
    return tuple(map(tuple, edge))


def joined():
    cells = read("bbs_cell_incidences.json.gz")
    detection = {(tuple(r["cell"]), r["year"]): presence(r) for r in cells["rows"]}
    bridge = {(key(r["edge"]), r["year"]): r for r in read("plant_bird_bridge_inputs.json.gz")["rows"]}
    rows = []
    cell_blocks = {}
    for obs in read("bbs_landscape_frame.json.gz")["rows"]:
        edge, block, y = key(obs["edge"]), tuple(obs["block"]), obs["year"]
        for c in edge:
            assert cell_blocks.setdefault(c, block) == block
        row = dict(obs, edge=edge, block=block)
        if (edge, y) in bridge:
            sample = bridge[edge, y]["full"]
            assert abs(row["photo_low"]-sample["low"])<1e-12 and abs(row["photo_high"]-sample["high"])<1e-12
            row.update(flora=sample["plant_jaccard"])
            row.update({k:sample[k] for k in PLANT_EFFORT})
            assert abs(row["photo_difference"] - (sample["low"]-sample["high"])) < 1e-9
        if all((c, y) in detection for c in edge):
            a, b = (detection[c, y] for c in edge)
            low, high = (similarity(a[g], b[g]) for g in ("low", "high"))
            if low is not None and high is not None:
                row.update(bbs_low=low, bbs_high=high, bbs_difference=low-high,
                           bbs_minus_photo=(low-high)-row["photo_difference"])
        rows.append(row)
    return pd.DataFrame(rows), cells["audit"]


def support(df):
    unique = df[df.year == YEARS[0]].copy()
    assert len(df) == 3 * len(unique) and df.groupby("edge").year.nunique().min() == 3
    ix = unique.groupby("block")
    return dict(edges=len(unique), cells=len({c for e in unique.edge for c in e}), blocks=len(ix),
                continents=unique.block.map(lambda b: b[0]).value_counts().to_dict(),
                crossing_combinations={f"{int(a)}active_{int(b)}inactive": len(g)
                                       for (a,b),g in unique.groupby(CROSS)},
                varying_crossing_blocks={k:int((ix[k].nunique()>1).sum()) for k in CROSS},
                informative_blocks=int((ix.size()>1).sum()))


def complete(df, fields):
    d = df.dropna(subset=fields)
    return d.groupby("edge", sort=False).filter(lambda g: len(g)==len(YEARS)).copy()


def estimate(df, controls, terms, targets):
    """Partial slopes using within-region-year variation and equal region-year weights."""
    columns = controls + terms + targets
    grouped = df.groupby(["block","year"], sort=False)
    matrix = (df[columns] - grouped[columns].transform("mean")).to_numpy()
    matrix /= np.sqrt(grouped.year.transform("size").to_numpy())[:, None]
    controls_x = matrix[:, :len(controls)]
    joint = matrix[:, len(controls):]
    adj = joint - controls_x @ np.linalg.lstsq(controls_x, joint, rcond=1e-10)[0]
    x = adj[:, :len(terms)]
    if np.linalg.matrix_rank(x, tol=1e-9) < len(terms):
        return None
    return np.linalg.lstsq(x, adj[:,len(terms):], rcond=1e-10)[0]


def associations(df, controls, terms, targets, transform):
    scale = transform(estimate(df, controls, terms, targets))
    grouped = df[df.year==YEARS[0]].groupby("block").size()
    blocks = [k for k,v in grouped.items() if v>1]
    loo = []
    for b in blocks:
        coef = estimate(df[df.block.map(lambda x:x!=b)], controls, terms, targets)
        if coef is not None:
            loo.append(transform(coef))
    result = {"estimable_omissions": len(loo), "informative_blocks":len(blocks)}
    for i,target in enumerate(targets):
        result[target] = []
        for j,v in enumerate(scale[:,i]):
            record = {"estimate":float(v), "interval":None}
            if len(loo)==len(blocks) and len(loo)>2:
                sample = np.stack(loo)[:,j,i]
                se = np.sqrt((len(sample)-1)*np.mean((sample-sample.mean())**2))
                margin = t.ppf(.975,len(sample)-1)*se
                record["interval"] = [v-margin, v+margin]
            result[target].append(record)
    return result


def prediction(df, target, extra_controls=()):
    blocks = {b:i for i,b in enumerate(sorted(set(df.block)))}
    groups = df.block.map(blocks).to_numpy()
    year, y = df.year.to_numpy(), df[[target]].to_numpy()
    base = CONTEXT + CROSS + list(extra_controls)
    losses = {}
    for name, terms in {"base":[], "flora":["flora"], "reach":REACH, "both":["flora", *REACH]}.items():
        x = df[base+terms].to_numpy()
        errors = []
        for g in blocks.values():
            annual = []
            for t0 in YEARS:
                tr = (groups!=g) & (year==t0)
                ts = (groups==g) & (year==t0)
                p = ridge_predict(x[tr],y[tr],groups[tr],year[tr],x[ts])
                annual.append(float(np.mean((y[ts]-p)**2)))
            errors.append(np.mean(annual))
        losses[name] = np.array(errors)
    rng = np.random.default_rng(20261202)
    boot = rng.integers(len(blocks),size=(3999,len(blocks)))
    changes = {}
    for small,full in [("base","flora"),("base","reach"),("base","both"),("flora","both"),("reach","both"),("reach","flora")]:
        a,b = losses[small],losses[full]
        pct = 100*(1-b.mean()/a.mean())
        boots = 100*(1-b[boot].mean(axis=1)/a[boot].mean(axis=1))
        changes[full+"_over_"+small] = dict(improvement_percent=pct,
                conditional_bootstrap_interval=np.quantile(boots,[.025,.975]).tolist(),
                improved_blocks=int((b<a).sum()))
    return dict(region_equal_mse={k:float(v.mean()) for k,v in losses.items()}, changes=changes)


def main():
    df, audit = joined()
    primary = complete(df, ["bbs_difference"])
    fits = associations(primary, CONTEXT, CROSS,
                        ["bbs_difference","photo_difference","bbs_minus_photo","bbs_low","bbs_high","photo_low","photo_high"],
                        lambda v: np.vstack([v,v[0]-v[1]]))
    result = dict(survey_audit=audit, primary=dict(support=support(primary),
                  coefficient_order=["active","inactive","active_minus_inactive"], associations=fits))
    result["comparison"] = {}
    for label, target in (("photo_global","photo_low"),("bbs_north_america","bbs_low"),("photo_same_bbs","photo_low")):
        fields = ["flora",*REACH,target]
        if label=="photo_same_bbs":
            fields.append("bbs_low")
        d = complete(df, fields)
        terms = ["flora",*REACH]
        iqr = (d[terms].quantile(.75)-d[terms].quantile(.25)).to_numpy()
        coefs = associations(d, CONTEXT+CROSS, terms, [target], lambda v: v*iqr[:,None])
        result["comparison"][label] = dict(support=support(d), term_order=terms, iqr=iqr.tolist(),
                association_per_iqr=coefs, prediction=prediction(d,target))
    d = complete(df, ["flora",*REACH,"bbs_low","bbs_high",*PLANT_EFFORT])
    iqr = (d[terms].quantile(.75)-d[terms].quantile(.25)).to_numpy()
    result["after_initial_estimation"] = dict(
        common_support=support(d), extra_controls=PLANT_EFFORT, term_order=terms,
        association_per_iqr=associations(d, CONTEXT+CROSS+PLANT_EFFORT, terms,
            ["bbs_low","bbs_high","bbs_difference"],lambda v:v*iqr[:,None]),
        predictions={y:prediction(d,y,PLANT_EFFORT) for y in ("bbs_low","bbs_high")})
    result["source_capsules_sha256"] = {n:hashlib.sha256((DOCS/n).read_bytes()).hexdigest() for n in
             ("bbs_landscape_frame.json.gz","bbs_cell_incidences.json.gz","plant_bird_bridge_inputs.json.gz")}
    (DOCS/"bbs_rail_validation.json").write_text(json.dumps(result,allow_nan=False,indent=2),encoding="utf8")


if __name__=="__main__":
    with threadpool_limits(limits=1):
        main()
