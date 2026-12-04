"""Direct status contrasts within observed WorldCover centre states.

Same original 524 paired circle draws, not a new sample. Match 1000-km
blocks within each state, require >=10 shared blocks and 20 draw equivalents.
No cross-state causal interpretation or chronology.
"""
import argparse
from pathlib import Path
from collections import defaultdict
import json
import numpy as np
from analyze_observed_rail_cover_states import read_member,SAMPLE_SHA,CIRCLE_SHA,state,CATS,STATES,R,METRICS

def main(sample,circles,out):
    a=read_member(sample,SAMPLE_SHA,"global_unconditional_railkm_habitat.json")
    b=read_member(circles,CIRCLE_SHA,"railkm_worldcover_circles.json")
    lookup={(r["status_class"],r["draw"]):r for r in a["rows"] if r.get("measurement") is not None}
    by=defaultdict(lambda:defaultdict(lambda:[[],[]]))
    for r in b["rows"]:
        original=lookup[r["status_class"],r["draw"]]
        assert original["block1000"]==r["block1000"]
        v=state(original["measurement"])
        assert v.sum()==1 and np.count_nonzero(v)==1
        s=STATES[int(np.argmax(v))]
        vals=[]
        for rad in R:
            for m in METRICS:
                u,v,w=[x[rad][m] for x in r["measurements"]]
                vals.append(u-(v+w)/2)
        by[s][tuple(r["block1000"])][CATS.index(r["status_class"])].append(vals)
    results={}
    for s in STATES:
        blocks=by[s]
        shared=sorted(k for k,v in blocks.items() if all(len(z)>0 for z in v))
        n=[sum(len(v[j]) for v in blocks.values()) for j in (0,1)]
        if shared:
            weights=np.array([min(len(v) for v in blocks[k]) for k in shared])
        else:weights=np.array([])
        z={"sites":n,"shared_blocks":len(shared),"overlap_equivalents":int(weights.sum())}
        if len(shared)>=10 and weights.sum()>=20:
            x=np.array([np.mean(blocks[k][0],axis=0)-np.mean(blocks[k][1],axis=0) for k in shared])
            p=np.average(x,axis=0,weights=weights)
            rng=np.random.default_rng(20261204)
            ix=rng.integers(0,len(shared),size=(4999,len(shared)))
            sim=(weights[ix,None]*x[ix]).sum(axis=1)/weights[ix].sum(axis=1)[:,None]
            q=np.quantile(sim,[.025,.975],axis=0).T
            z["contrasts"]={rad:{m:{"value":float(p[i*len(METRICS)+j]),"interval95":q[i*len(METRICS)+j].tolist()} for j,m in enumerate(METRICS)} for i,rad in enumerate(R)}
        else:z["status"]="insufficient geographic overlap within physical state"
        results[s]=z
    ans={"method":"Within each observed 2021 centre-cover state, compare paired local rail-minus-control excess between mapped statuses on shared 1000-km spatial blocks, weighting by smaller sample count, bootstrap 4999 paired blocks. Exploratory; not causal and no actual train cessation chronology. No relaxed support gates.","results":results}
    out.parent.mkdir(parents=True,exist_ok=True)
    out.write_text(json.dumps(ans,indent=2,allow_nan=False))
    print("WITHIN_STATE_RESULT "+json.dumps(ans,allow_nan=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("sample","circles","out"):p.add_argument("--"+k,type=Path,required=True)
    main(**vars(p.parse_args()))
