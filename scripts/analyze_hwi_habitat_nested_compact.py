"""Reproduce the exploratory matched-boundary compact HWI contrasts.

Uses checked-in aggregates, not native occurrence records. Run from repository
root: python scripts/analyze_hwi_habitat_nested_compact.py
"""
import json
from collections import Counter
import numpy as np
from scipy.stats import t
from threadpoolctl import threadpool_limits
from analyze_bbs_rail_validation import joined, read, key, complete, estimate
from build_bbs_rail_validation import CONTEXT, CROSS, DOCS

EFFORT = [f"plant_{x}_{y}" for x in ("records", "observers", "species")
          for y in ("mean", "gap")]
MODELS = {
    "base": CONTEXT,
    "effort": CONTEXT + EFFORT,
    "flora": CONTEXT + EFFORT + ["flora"],
    "flora_height": CONTEXT + EFFORT + ["flora", "height_similarity", "height_level"],
}


def fit(df, controls, target):
    z = estimate(df, controls, CROSS, [target])
    if z is None:
        raise ValueError("Crossing terms not identifiable")
    a, b = z[:, 0]
    return np.array([a, b, a-b])


def interval(full, samples):
    samples = np.asarray(samples)
    se = np.sqrt((len(samples)-1)*np.mean((samples-samples.mean(axis=0))**2, axis=0))
    d = t.ppf(.975, len(samples)-1)*se
    return np.stack([full, full-d, full+d], axis=-1)


def panel(df, target, models):
    sizes = Counter(df.loc[df.year.eq(2023), "block"])
    groups = [g for g,n in sizes.items() if n > 1]
    full, loo = {}, {}
    for name, controls in models.items():
        full[name] = fit(df, controls, target)
        loo[name] = np.stack([fit(df.loc[df.block.map(lambda x: x != g)],
                                  controls, target) for g in groups])
    out = {"pairs": len(df)//3, "blocks": len(sizes), "informative": len(groups),
           "models": {m: dict(zip(("active", "inactive", "contrast"),
                                   interval(full[m], loo[m]).tolist()))
                      for m in models}, "changes": {}}
    names = list(models)
    for a,b in zip(names,names[1:]):
        out["changes"][b+"_minus_"+a] = interval(
            full[b][2]-full[a][2], loo[b][:,2]-loo[a][:,2]).tolist()
    return out


def main():
    df, _ = joined()
    bridge = {(key(r["edge"]), r["year"]): r["full"]
              for r in read("plant_bird_bridge_inputs.json.gz")["rows"]}
    for field in ("height_similarity", "height_level"):
        df[field] = [bridge.get((r.edge, r.year), {}).get(field, np.nan)
                     for r in df.itertuples()]
    p = complete(df, ["bbs_difference"])
    g = complete(df, ["flora", *EFFORT, "height_similarity", "height_level"])
    n = complete(g, ["bbs_difference"])
    assert (len(df), len(p), len(g), len(n)) == (1611, 546, 618, 267)
    result = {
        "primary_bbs_check": panel(p, "bbs_difference", {"base": CONTEXT}),
        "global_photo": panel(g, "photo_difference", MODELS),
        "north_photo": panel(n, "photo_difference", MODELS),
        "north_bbs": panel(n, "bbs_difference", MODELS),
    }
    saved = json.loads((DOCS/"hwi_habitat_nested_compact_results.json").read_text())
    for panel_name, value in result.items():
        expected = saved[panel_name]
        for k in ("pairs", "blocks", "informative"):
            assert value[k] == expected[k], (panel_name, k)
        for model, terms in value["models"].items():
            for term, triple in terms.items():
                np.testing.assert_allclose(triple, expected["models"][model][term],
                                           atol=2e-6, rtol=0)
        for k, triple in value["changes"].items():
            np.testing.assert_allclose(triple, expected["changes"][k], atol=2e-6, rtol=0)
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        main()
