"""Four-arm common-region test of the state-by-status edge-density interaction.
Use exactly the same original paired circle archive, no new geography or imagery.
"""
import argparse,json
from pathlib import Path
from collections import defaultdict
import numpy as np
from analyze_observed_rail_cover_states import read_member,SAMPLE_SHA,CIRCLE_SHA,state,CATS,STATES

def run(sample,circles,out):
    a=read_member(sample,SAMPLE_SHA,"global_unconditional_railkm_habitat.json")
    b=read_member(circles,CIRCLE_SHA,"railkm_worldcover_circles.json")
    lookup={(r["status_class"],r["draw"]):r for r in a["rows"] if r.get("measurement") is not None}
    assert len(lookup)==985 and len(b["rows"])==524
    by=defaultdict(lambda:[[[],[]],[[],[]]])
    radii=("100","500","1000")
    metrics=("edge_natural","edge_crop_built")
    for r in b["rows"]:
        orig=lookup[r["status_class"],r["draw"]]
        assert orig["block1000"]==r["block1000"]
        v=state(orig["measurement"])
        assert v.sum()==1 and np.count_nonzero(v)==1
        name=STATES[int(np.argmax(v))]
        if name not in ("natural_open","tree"):continue
        values=[]
        for rad in radii:
            for m in metrics:
                x,y,z=[q[rad][m] for q in r["measurements"]]
                values.append(x-(y+z)/2)
        by[tuple(r["block1000"])][("natural_open","tree").index(name)][CATS.index(r["status_class"])].append(values)
    keys=sorted(k for k,v in by.items() if all(len(a)>0 for g in v for a in g))
    w=np.array([min(len(a) for g in by[k] for a in g) for k in keys],float)
    ans={"method":"Within each common 1000km block compare active-minus-inactive among tree and open centre states, then tree-minus-open; weighted by smallest count across all four arms. Same fixed circles; all radii and two endpoints specified before analysis. Minimum 10 common blocks and 20 four-arm equivalents; not causal or independent replication.","shared_four_arm_blocks":len(keys),"overlap_equivalents":int(w.sum()),"state_counts":[[sum(len(v[i][j]) for v in by.values()) for j in range(2)] for i in range(2)]}
    if len(keys)<10 or w.sum()<20:
        ans["status"]="insufficient common four-arm geographic support"
    else:
        d=np.array([[np.mean(by[k][i][0],axis=0)-np.mean(by[k][i][1],axis=0) for i in range(2)] for k in keys])
        X=d[:,1]-d[:,0]
        rng=np.random.default_rng(20261204)
        ix=rng.integers(0,len(keys),size=(4999,len(keys)))
        p=np.average(X,weights=w,axis=0)
        sim=(w[ix,None]*X[ix]).sum(axis=1)/w[ix].sum(axis=1)[:,None]
        ci=np.quantile(sim,[.025,.975],axis=0).T
        ans.update(status="estimated",contrasts={rad:{m:[float(p[i*2+j]),*ci[i*2+j].tolist()] for j,m in enumerate(metrics)} for i,rad in enumerate(radii)})
    out.parent.mkdir(parents=True,exist_ok=True)
    out.write_text(json.dumps(ans,indent=2,allow_nan=False))
    print("FOUR_ARM_RESULT "+json.dumps(ans,allow_nan=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("sample","circles","out"):p.add_argument("--"+k,type=Path,required=True)
    run(**vars(p.parse_args()))
