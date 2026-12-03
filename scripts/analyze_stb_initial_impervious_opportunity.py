"""Opportunity-standardized STB transitions from authenticated archived block means.

Ratios of equal-block mean area fractions; not mean per-site conditional rates.
Same legal-event cohort, descriptive, no causal control.
"""
import argparse, hashlib, json, zipfile
from pathlib import Path
import numpy as np
SHA="f5bcd1b715eda090fef669ac04c05272acaec7d6b2c7064ab8666c24a11f9bb6"
def main(src,out):
    assert hashlib.sha256(src.read_bytes()).hexdigest()==SHA
    with zipfile.ZipFile(src) as z:
        names=[n for n in z.namelist() if n.rsplit("/",1)[-1]=="stb_directed_transition.json"]
        assert len(names)==1
        d=json.loads(z.read(names[0]))
    result={}
    for kind,rows in d["anonymous_block_means"].items():
        assert len(rows)=={"abandoned":59,"railbanked":38}[kind]
        keys=[]
        for role in ("near","background"):
            keys += [f"directed_{role}_baseline_impervious"]
            keys += [f"directed_{role}_path_I_{a}_{b}" for a in ("F","I","O") for b in ("F","I","O")]
        X=np.array([[r["values"][k] for k in keys] for r in rows])
        def get(x,role,key):return x[...,keys.index(f"directed_{role}_{key}")]
        def calc(x):
            out={}
            for role in ("near","background"):
                den=get(x,role,"baseline_impervious")
                assert np.all(den>0)
                p=lambda a,b:get(x,role,f"path_I_{a}_{b}")/den
                assert np.max(abs(sum(p(a,b) for a in ("F","I","O") for b in ("F","I","O"))-1))<1e-9
                out[role]={"baseline_impervious":den,
                    "end_forest":sum(p(a,"F") for a in ("F","I","O")),
                    "end_other":sum(p(a,"O") for a in ("F","I","O")),
                    "end_impervious":sum(p(a,"I") for a in ("F","I","O")),
                    "early_forest_retained":p("F","F"),
                    "later_forest_from_impervious":p("I","F"),
                    "later_forest_via_other":p("O","F"),
                    "left_impervious_then_returned":p("O","I")+p("F","I"),
                    "ever_nonimpervious_at_observed_epochs":1-p("I","I")}
            out["near_minus_background"]={k:out["near"][k]-out["background"][k] for k in out["near"]}
            return out
        mu=X.mean(axis=0)
        rng=np.random.default_rng(20261204)
        # Preserve pairing of near and background within each block.
        ix=rng.integers(0,len(rows),size=(4999,len(rows)))
        means=X[ix].mean(axis=1)
        point,boot=calc(mu),calc(means)
        result[kind]={"blocks":len(rows),"dockets":sum(r["n_dockets"] for r in rows),
            "metrics":{role:{k:{"estimate":float(v),"interval95":np.quantile(boot[role][k],[.025,.975]).tolist()}
                for k,v in vals.items()} for role,vals in point.items()}}
    ans={"source_sha256":SHA,"method":"Condition on baseline impervious class by dividing equal-block mean joint path area by equal-block mean baseline impervious area. Paired block bootstrap 4999 draws; initial-impervious opportunity weighted by area; not mean conditional site probability. Observed state at pre1, post0, post1, not exact transition times. Other includes all valid nonforest/nonimpervious classes. Descriptive, retrospective, no active-line control.", "results":result}
    out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(ans,indent=2,allow_nan=False))
    print("OPPORTUNITY_RESULT "+json.dumps(ans,allow_nan=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--src",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    main(**vars(p.parse_args()))
