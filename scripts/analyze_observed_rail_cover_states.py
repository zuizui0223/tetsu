"""Physically observed rail-cover states, local edge composition, and HWI.

Classify the original sampled centre pixels, not inferred operation history.
State-specific HWI contrasts compare status at matched *predicted* state composition.
Sparse state support is not repaired by outcome-dependent pooling.
"""
import argparse
from collections import Counter, defaultdict
import hashlib
import json
import zipfile
from pathlib import Path

import numpy as np
from threadpoolctl import threadpool_limits


CATS=("active_normal","inactive_normal")
STATES=("built","natural_open","tree","other")
SAMPLE_SHA="8499d32d2e29482c2b233d8f609af103034ee82b1e71198089e16f46d8b88e1e"
CIRCLE_SHA="4bf477257c28aeb5a973b1cd7fe9fde81aa8826892f6684da2bbc706f1e48f7f"
MEASURE_SHA="91e0cc684b16f6cfa23a8fc31ea1ef5845fed44e748fc06c84e316e740849c18"
R=("100","500","1000")
METRICS=("forest_fraction","built_fraction","edge_all","edge_natural","edge_crop_built","edge_excess")
def read_member(p,sha,member):
    assert hashlib.sha256(p.read_bytes()).hexdigest()==sha
    with zipfile.ZipFile(p) as z:
        names=[n for n in z.namelist() if n.rsplit("/",1)[-1]==member]
        assert len(names)==1
        return json.loads(z.read(names[0]))

def state(m):
    # Three mutually exclusive majorities of the same central sample.
    a,b=m["all_open"],m["natural_open"]
    v=np.array([a["center_built_majority"],b["open_center"],a["center_tree_majority"]],float)
    if not (np.isfinite(v).all() and (v>=-1e-10).all() and v.sum()<=1+1e-10):
        raise ValueError("Centre-state overlap")
    return np.r_[v,max(0.,1-v.sum())]

def counts(rows):
    b=sorted({tuple(r["block1000"]) for r in rows})
    ids={k:i for i,k in enumerate(b)}
    M=np.zeros((len(b),2,4))
    for r in rows:
        M[ids[tuple(r["block1000"])],CATS.index(r["status_class"])]+=state(r["measurement"])
    n=M.sum(axis=2)
    rng=np.random.default_rng(20261204)
    ix=rng.integers(0,len(b),size=(3999,len(b)))
    sm=M[ix].sum(axis=1)
    p=M.sum(axis=0)/n.sum(axis=0)[:,None]
    sim=sm/sm.sum(axis=2)[:,:,None]
    common=(n>0).all(axis=1)
    w=n[common].min(axis=1)
    q=M[common]/n[common,:,None]
    common_diff=(w[:,None]*(q[:,0]-q[:,1])).sum(axis=0)/w.sum()
    jj=rng.integers(0,len(w),size=(3999,len(w)))
    common_sim=(w[jj,None]*(q[jj,0]-q[jj,1])).sum(axis=1)/w[jj].sum(axis=1)[:,None]
    return {"sites":n.sum(axis=0).astype(int).tolist(),"states":STATES,
        "counts":M.sum(axis=0).astype(int).tolist(),"proportions":p.tolist(),
        "interval95":np.quantile(sim,[.025,.975],axis=0).transpose(1,2,0).tolist(),
        "active_minus_inactive":(p[0]-p[1]).tolist(),
        "active_minus_inactive_interval95":np.quantile(sim[:,0]-sim[:,1],[.025,.975],axis=0).T.tolist(),
        "common_blocks":int(common.sum()),"overlap_equivalents":int(w.sum()),
        "common_difference":common_diff.tolist(),
        "common_interval95":np.quantile(common_sim,[.025,.975],axis=0).T.tolist()}

def circle_analysis(sample,circles):
    original={ (r["status_class"],r["draw"]):r for r in sample["rows"] if r.get("measurement") is not None}
    assert Counter(k[0] for k in original)==dict(zip(CATS,(479,506)))
    rr=circles["rows"]
    assert Counter(r["status_class"] for r in rr)==dict(zip(CATS,(241,283)))
    by=defaultdict(list)
    for r in rr:
        o=original[r["status_class"],r["draw"]]
        assert r["block1000"]==o["block1000"]
        v=state(o["measurement"]);assert v.sum()==1 and np.count_nonzero(v)==1
        s=STATES[int(np.argmax(v))]
        by[r["status_class"],s].append(r)
    results={}
    for cat in CATS:
        results[cat]={}
        for s in STATES:
            rows=by[cat,s]
            blocks=defaultdict(list)
            for r in rows:
                vals=[]
                for rad in R:
                    for m in METRICS:
                        a,b,c=[t[rad][m] for t in r["measurements"]]
                        vals.append(a-(b+c)/2)
                blocks[tuple(r["block1000"])].append(vals)
            z={"sites":len(rows),"blocks":len(blocks)}
            if len(rows)>=30 and len(blocks)>=15:
                # Draw-weighted paired excess, resampling whole blocks.
                b=sorted(blocks);x=np.array([np.sum(blocks[k],axis=0) for k in b])
                n=np.array([len(blocks[k]) for k in b])
                p=x.sum(axis=0)/n.sum()
                rng=np.random.default_rng(20261204)
                ix=rng.integers(0,len(b),size=(3999,len(b)))
                sim=x[ix].sum(axis=1)/n[ix].sum(axis=1)[:,None]
                q=np.quantile(sim,[.025,.975],axis=0).T
                z["estimates"]={rad:{m:{"value":float(p[i*len(METRICS)+j]),"interval95":q[i*len(METRICS)+j].tolist()}
                    for j,m in enumerate(METRICS)} for i,rad in enumerate(R)}
            else:z["status"]="insufficient state-specific support"
            results[cat][s]=z
    return {"original":counts(list(original.values())),
        "complete_circle":counts([original[r["status_class"],r["draw"]] for r in rr]),
        "local_state_excess":results}

def main(sample,circles,out):
    a=read_member(sample,SAMPLE_SHA,"global_unconditional_railkm_habitat.json")
    b=read_member(circles,CIRCLE_SHA,"railkm_worldcover_circles.json")
    ans={"method":"Observed 2021 centre cover majority: built, shrub/grass/bare, tree, or residual mixed/other. Not inferred post-cessation state transitions. Original probability sample and conditional circle sample separate. State-specific local excess uses existing paired circles. No causal inference or biological response estimation.",
        "physical":circle_analysis(a,b)}
    out.parent.mkdir(parents=True,exist_ok=True)
    out.write_text(json.dumps(ans,indent=2,allow_nan=False))
    print("STATE_RESULT "+json.dumps(ans,allow_nan=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("sample","circles","out"):p.add_argument("--"+k,type=Path,required=True)
    with threadpool_limits(limits=1):main(**vars(p.parse_args()))
