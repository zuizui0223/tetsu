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
import pandas as pd
from threadpoolctl import threadpool_limits

from analyze_hwi_crossing_habitat_prediction import prepare, read_zip, FRAME_SHA
from analyze_hwi_earthenv_spatial_configuration import build_frame
from analyze_hwi_landscape_mixing import panel, support
from build_bbs_rail_validation import CONTEXT, CROSS

CATS=("active_normal","inactive_normal")
STATES=("built","natural_open","tree","other")
SAMPLE_SHA="8499d32d2e29482c2b233d8f609af103034ee82b1e71198089e16f46d8b88e1e"
CIRCLE_SHA="4bf477257c28aeb5a973b1cd7fe9fde81aa8826892f6684da2bbc706f1e48f7f"
MEASURE_SHA="91e0cc684b16f6cfa23a8fc31ea1ef5845fed44e748fc06c84e316e740849c18"
R=("100","500","1000")
METRICS=("forest_fraction","built_fraction","edge_all","edge_natural","edge_crop_built","edge_excess")
def read_member(p,sha,member):
    return read_zip(p,sha,member)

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

def crossing_analysis(f,g):
    rows,models,qa=prepare(f,g)
    assert qa["boundaries"]==532 and qa["active_varying_blocks"]==27
    raw={tuple(sorted((tuple(r["a"]),tuple(r["b"])))):r for r in g["rows"]}
    rich={int(y):{tuple(sorted((tuple(r["a"]),tuple(r["b"])))):r for r in f["years"][y]}
          for y in ("2023","2024","2025")}
    fields=list(f["model_fields"])
    d=[]
    for r in build_frame().to_dict("records"):
        m=raw[r["edge"]]["status"]
        if not all(m[c].get("complete_raster",False) for c in CATS):continue
        z=rich[r["year"]][r["edge"]]
        assert abs(r["photo_difference"]+z["difference_jaccard"])<1e-10
        r.update({k:float(z[k]) for k in fields})
        for c in CATS:
            v=m[c];n=v["n_crossing"]
            x=state(v["measurement"]) if n else np.zeros(4)
            assert abs(x.sum()-int(n>0))<1e-10
            r.update({c+"_"+s:float(p) for s,p in zip(STATES,x)})
            r["log_cross_count_"+c]=np.log1p(n)
            r["log_selected_"+c]=np.log1p(v["n_selected"])
        d.append(r)
    d=pd.DataFrame(d);assert len(d)==532*3
    out={}
    for name,df,kind in (("global_photo",d,"photo"),("north_photo",d[d.bbs_difference.notna()],"photo"),("north_bbs",d[d.bbs_difference.notna()],"bbs")):
        a=df[df.year.eq(2023)]
        z={"support":support(df),"state_support":{}}
        for c in CATS:
            p=a[a["cross_"+c]>0]
            z["state_support"][c]={s:{"nonzero":int((p[c+"_"+s]>1e-10).sum()),
                "pure":int((p[c+"_"+s]>1-1e-10).sum()),
                "varying_blocks":int((p.groupby("block")[c+"_"+s].agg(lambda x:x.max()-x.min())>1e-10).sum()),
                "mean":float(p[c+"_"+s].mean())} for s in STATES}
        # Other is the fourth, omitted state. Contrast both statuses at pure states
        # only when each has >=10 observed pure cases and >=5 within-status varying blocks.
        good=[s for s in STATES if all(z["state_support"][c][s]["pure"]>=10 and
                  z["state_support"][c][s]["varying_blocks"]>=5 for c in CATS)]
        z["pure_state_contrasts_supported"]=good
        terms=CROSS+[c+"_"+s for c in CATS for s in STATES[:3]]
        if len(good)<2 or min(z["support"]["varying_crossing_blocks"])<(20 if name=="global_photo" else 2):
            z["status"]="insufficient matched-state support";out[name]=z;continue
        controls=[x for x in fields if x not in CROSS]+["log_cross_count_"+c for c in CATS]+["log_selected_"+c for c in CATS]
        targets=[kind+"_"+s for s in ("difference","low","high")]
        def transform(m):
            result={}
            for j,k in enumerate(("difference","low","high")):
                for s in good:
                    a,b=m[0,j],m[1,j]
                    if s!="other":
                        i=STATES.index(s)
                        a+=m[2+i,j];b+=m[5+i,j]
                    result[k+"_status_contrast_"+s]=a-b
                for i,s in enumerate(good):
                    for v in good[i+1:]:
                        result[k+"_"+s+"_minus_"+v]=result[k+"_status_contrast_"+s]-result[k+"_status_contrast_"+v]
            return result
        z["model"]=panel(df,list(dict.fromkeys(controls)),terms,targets,transform)
        out[name]=z
    return out

def main(sample,circles,frame,measurement,out):
    a=read_member(sample,SAMPLE_SHA,"global_unconditional_railkm_habitat.json")
    b=read_member(circles,CIRCLE_SHA,"railkm_worldcover_circles.json")
    f=read_member(frame,FRAME_SHA,"frozen_hwi_537_frame.json")
    g=read_member(measurement,MEASURE_SHA,"hwi_point_scoped_crossing_edge.json")
    ans={"method":"Observed 2021 centre cover majority: built, shrub/grass/bare, tree, or residual mixed/other. Not inferred post-cessation state transitions. Original probability sample and conditional circle sample separate. State-specific local excess uses existing paired circles. HWI contrast conditioned on sampled state proportions, original rich context and crossing counts; pure-state support gate; observational, exploratory, not movement or causal effects.",
        "physical":circle_analysis(a,b),"crossing":crossing_analysis(f,g)}
    out.parent.mkdir(parents=True,exist_ok=True)
    out.write_text(json.dumps(ans,indent=2,allow_nan=False))
    slim={"physical":{"original":ans["physical"]["original"],"complete_circle":ans["physical"]["complete_circle"],
           "state_support":{c:{s:{k:v for k,v in t.items() if k!="estimates"} for s,t in a.items()} for c,a in ans["physical"]["local_state_excess"].items()}},
           "crossing":ans["crossing"]}
    print("STATE_RESULT "+json.dumps(slim,allow_nan=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("sample","circles","frame","measurement","out"):p.add_argument("--"+k,type=Path,required=True)
    with threadpool_limits(limits=1):main(**vars(p.parse_args()))
