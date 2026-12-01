"""Retrospective same-boundary comparison; no new raster retrieval or causal inference."""
import json
import math
from pathlib import Path
from statistics import mean

SOURCE = Path(__file__).resolve().with_name("global_edge_trajectory.json")
rows = json.loads(SOURCE.read_text())
def key(r):
    return (tuple(map(tuple, r["edge"])), r["year"])
def index(source, lag):
    selected = [r for r in rows if r["source"] == source and r["lag"] == lag and r.get("baseline_contrast", 0) > 0]
    result = {key(r): r for r in selected}
    assert len(result) == len(selected), "duplicate boundary-year"
    return result
def same(a, b):
    return a["baseline_contrast"] == b["baseline_contrast"] and math.isclose(a["edge_km"], b["edge_km"], rel_tol=0, abs_tol=1e-7)
def retained(r):
    return r.get("retained_km", 0) / r["edge_km"]
def summary(rs):
    return {
        "boundaries": len(rs),
        "baseline_sections": sum(r["baseline_contrast"] for r in rs),
        "retained_sections": sum(r.get("retained", 0) for r in rs),
        "converged_sections": sum(r.get("converged", 0) for r in rs),
        "forest_open_sections": sum(r.get("open_in_forest", 0) for r in rs),
        "closed_to_forest": sum(r.get("closed_to_forest", 0) for r in rs),
        "mean_retention": mean(map(retained, rs)),
        "mean_convergence": mean(r.get("converged_km", 0)/r["edge_km"] for r in rs),
    }
def loo(x):
    vals = [mean(x[:i]+x[i+1:]) for i in range(len(x))]
    return [min(vals), max(vals)]
a,b = index("OHM", 1), index("OHM", 5)
c,d = index("OHM_cont", 1), index("OHM_cont", 5)
keys = sorted(k for k in a.keys() & b.keys() if same(a[k],b[k]))
assert len({k[0] for k in keys}) == len(keys), "multiple years per boundary"
matched = [k for k in keys if k in c and k in d and same(c[k],d[k])]
delta = [retained(b[k])-retained(a[k]) for k in keys]
did = [retained(b[k])-retained(a[k])-retained(d[k])+retained(c[k]) for k in matched]
result = {
    "one_year": summary([a[k] for k in keys]),
    "five_year": summary([b[k] for k in keys]),
    "mean_change": mean(delta),
    "direction": {"negative": sum(v < -1e-9 for v in delta), "positive": sum(v > 1e-9 for v in delta), "unchanged": sum(abs(v)<=1e-9 for v in delta)},
    "loo_change": loo(delta),
    "matched": {"n":len(matched), "end_1":mean(retained(a[k]) for k in matched), "end_5":mean(retained(b[k]) for k in matched), "cont_1":mean(retained(c[k]) for k in matched), "cont_5":mean(retained(d[k]) for k in matched), "difference_of_changes":mean(did), "loo":loo(did)},
    "limitations": ["Aggregate equal baseline counts and lengths cannot certify identical valid pixels at both times.", "Map ending dates are not verified train cessation dates; continuation is a map proxy.", "Retrospective descriptive comparison, no independent event or causal inference; no p-values.", "Boundary persistence is not forest-edge-specific, and loss is not necessarily convergence."],
}
print(json.dumps(result, indent=2))
