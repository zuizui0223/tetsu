"""Pair spatial, within-boundary, and butterfly tests on the published plant–bird panel."""
from collections import Counter
import gzip
import hashlib
import json

import numpy as np
from scipy.stats import t
from threadpoolctl import threadpool_limits

from analyze_plant_bird_bridge import DOCS, edge_key, panel, partitions, ridge_predict

OUTCOMES = ("low", "high", "low_minus_high")


def slopes(nuisance, focal, y, blocks, years):
    index, counts = partitions(blocks, years)
    index = index.ravel()
    matrix = np.column_stack((nuisance, focal, y))
    for group in np.unique(index):
        ids = index == group
        matrix[ids] -= matrix[ids].mean(axis=0)
    keep = counts[index] > 1
    matrix = matrix[keep] / np.sqrt(counts[index][keep, None])
    n = nuisance.shape[1]
    # Normalize nuisance columns before fitting to avoid arbitrary unit effects.
    c = matrix[:, :n]
    norm = np.linalg.norm(c, axis=0)
    c = c[:, norm > 1e-9] / norm[norm > 1e-9]
    joint = matrix[:, n:]
    res = joint - c @ np.linalg.lstsq(c, joint, rcond=1e-9)[0]
    f = res[:, :focal.shape[1]]
    if np.linalg.matrix_rank(f, tol=1e-8) != f.shape[1]:
        raise ValueError("Unidentified focal slope")
    return np.linalg.lstsq(f, res[:, f.shape[1]:], rcond=1e-9)[0]


def jackknife(blocks, years, fit):
    sizes = Counter(blocks[years == years.min()])
    informative = sorted(g for g, n in sizes.items() if n > 1)
    obs = fit(np.ones(len(blocks), dtype=bool))
    reps = [fit(blocks != g) for g in informative]
    out = {}
    for k, value in obs.items():
        vals = np.stack([rep[k] for rep in reps])
        spread = t.ppf(.975, len(reps)-1)*vals.std(axis=0)*np.sqrt(len(reps)-1)
        out[k] = dict(estimate=value.tolist(), lower=(value-spread).tolist(),
                      upper=(value+spread).tolist())
    return len(informative), out


def prepared(rows, half=None):
    x, y, blocks, yrs, qa = panel(rows, half)
    return x, y, blocks, yrs, {k:v for k,v in qa.items() if k != "base_fields"}


def time_changes(rows, half, plant_unit):
    x, y, blocks, yr, support = prepared(rows, half)
    # panel() returns the same sorted set of physical boundaries each year.
    n = support["pairs"]
    assert np.array_equal(blocks[:2*n], blocks[n:])
    dx, dy = x[n:] - x[:-n], y[n:] - y[:-n]
    b, periods = blocks[n:], yr[n:]
    observed_iqr = float(np.ptp(np.quantile(dx[:, -1], [.25, .75])))
    def fit(m):
        val = slopes(dx[m, :-1], dx[m, -1:], dy[m], b[m], periods[m])[0]
        return {"per_site_iqr": val * plant_unit, "per_change_iqr": val * observed_iqr}
    informative, estimates = jackknife(b, periods, fit)
    return dict(support=support, informative_blocks=informative,
                adjacent_year_differences=len(dy), observed_change_iqr=observed_iqr,
                associations=estimates)


def join_panel(rows, aux, field):
    joined = []
    for r in rows:
        a = aux[(r["year"],edge_key(r))][field]
        if a is not None:
            joined.append((r, a))
    common = set.intersection(*({edge_key(r) for r,a in joined if r["year"]==y}
                               for y in (2023,2024,2025)))
    joined = sorted(((r,a) for r,a in joined if edge_key(r) in common),
                    key=lambda item:(item[0]["year"],edge_key(item[0])))
    x,y,b,yr,support = prepared([r for r,a in joined])
    fields = sorted(joined[0][1])
    extra = np.array([[a[k] for k in fields] for r,a in joined])
    return x,y,b,yr,support,fields,extra


def measured_edge(rows, aux, plant_unit):
    x,y,b,yr,support,fields,z = join_panel(rows,aux,"habitat")
    def fit(m):
        base = slopes(x[m,:-1], x[m,-1:], y[m], b[m], yr[m])[0] * plant_unit
        adjusted = slopes(np.column_stack((x[m,:-1],z[m])), x[m,-1:], y[m],
                          b[m], yr[m])[0] * plant_unit
        return {"before":base,"with_crossing_habitat":adjusted,"after_minus_before":adjusted-base}
    informative, estimates = jackknife(b,yr,fit)
    nonzero = {k:int((z[yr==2023,i]>0).sum()) for i,k in enumerate(fields)}
    return dict(support=support, informative_blocks=informative,
                boundaries_with_nonzero_habitat=nonzero,associations=estimates)


def held_out(x, butterfly, y, blocks, year):
    groups = np.unique(blocks)
    boot = np.random.default_rng(20261202).integers(len(groups), size=(3999,len(groups)))
    result = {}
    for scheme in ("spatial","forward"):
        loss = []
        for g in groups:
            models = []
            for design in (x, np.column_stack((x,butterfly))):
                annual = []
                for yy in (np.unique(year) if scheme=="spatial" else [2025]):
                    tr = (blocks!=g) & (year==yy if scheme=="spatial" else year<yy)
                    te = (blocks==g) & (year==yy)
                    pred = ridge_predict(design[tr],y[tr],blocks[tr],year[tr],design[te])
                    annual.append(((y[te]-pred)**2).mean(axis=0))
                models.append(np.mean(annual,axis=0))
            loss.append(models)
        loss = np.array(loss)
        old, new = loss[:,0],loss[:,1]
        gain = 100*(old-new).mean(axis=0)/old.mean(axis=0)
        boot_gain = 100*(old-new)[boot].mean(axis=1)/old[boot].mean(axis=1)
        result[scheme] = dict(plant_mse=old.mean(axis=0).tolist(), joint_mse=new.mean(axis=0).tolist(),
              gain_percent=gain.tolist(), positive_blocks=(old>new).sum(axis=0).tolist(),
              fixed_prediction_range=np.quantile(boot_gain,[.025,.975],axis=0).tolist())
    return result


def butterfly_panel(rows, aux, plant_unit):
    x,y,b,yr,support,fields,extra = join_panel(rows,aux,"butterfly")
    j = fields.index("similarity")
    butterfly = extra[:, j:j+1]
    controls = np.column_stack((x[:,:-1], np.delete(extra, j, axis=1)))
    plant = x[:,-1:]
    bf_quartiles = np.quantile(butterfly,[.25,.75])
    focal = np.column_stack((plant,butterfly))
    def fit(m):
        base = slopes(controls[m],plant[m],y[m],b[m],yr[m])[0] * plant_unit
        joint = slopes(controls[m],focal[m],y[m],b[m],yr[m])
        p = joint[0] * plant_unit
        plant_butterfly = slopes(controls[m],plant[m],butterfly[m],b[m],yr[m])[0] * plant_unit
        return dict(plant_to_butterfly=plant_butterfly, plant_to_bird=base,
                    plant_given_butterfly=p, butterfly_given_plant=joint[1]*np.ptp(bf_quartiles),
                    plant_after_minus_before=p-base)
    informative, estimates = jackknife(b,yr,fit)
    cv = held_out(np.column_stack((controls,plant)),butterfly,y,b,yr)
    return dict(support=support, informative_blocks=informative, butterfly_quartiles=bf_quartiles.tolist(),
                associations=estimates, prediction=cv)


def main():
    old_file = DOCS/"plant_bird_bridge_inputs.json.gz"
    new_file = DOCS/"plant_bird_butterfly_inputs.json.gz"
    rows = json.loads(gzip.decompress(old_file.read_bytes()))["rows"]
    src = json.loads(gzip.decompress(new_file.read_bytes()))
    assert src["bridge_sha256"] == hashlib.sha256(old_file.read_bytes()).hexdigest()
    aux = {(r["year"],edge_key(r)):r for r in src["rows"]}
    assert len(aux)==len(rows)==618 and set(aux)=={(r["year"],edge_key(r)) for r in rows}
    prior = json.loads((DOCS/"plant_bird_bridge_results.json").read_bytes())
    unit = np.ptp(prior["predictor_quartiles"]["plant_jaccard"])
    x,y,b,yr,support = prepared(rows)
    original = slopes(x[:,:-1],x[:,-1:],y,b,yr)[0]*unit
    expected = prior["panels"]["full"]["associations"]["models"]["both"]["plant_jaccard"]
    np.testing.assert_allclose(original,[expected[k]["estimate"] for k in OUTCOMES],atol=1e-9)
    out = dict(input_sha256=hashlib.sha256(new_file.read_bytes()).hexdigest(),
               outcomes=OUTCOMES, plant_iqr=unit, original_replay=original.tolist(),
               gbif_summary=dict(cell_years=len(src["cells"]),
                 identified_records=sum(c["identified"] for c in src["cells"]),
                 total_query_records=sum(c["total"] for c in src["cells"]),
                 eligible_cell_years=sum(c["species"]>=20 and c["identified"]>=50 for c in src["cells"])),
               habitat=measured_edge(rows,aux,unit), temporal={}, butterfly=butterfly_panel(rows,aux,unit))
    for name,half in (("full",None),("plants0_birds1",0),("plants1_birds0",1)):
        out["temporal"][name] = time_changes(rows,half,unit)
    (DOCS/"plant_bird_butterfly_results.json").write_text(json.dumps(out,indent=2,allow_nan=False),encoding="utf8")


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        main()
