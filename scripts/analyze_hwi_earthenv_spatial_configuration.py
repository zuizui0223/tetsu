"""Test whether forest configuration modifies the HWI railway contrast.

Pre-specified before raster extraction. Primary: 2-km 50% tree-dominated
adjacency excess, conditional on tree composition. Fixed 537-boundary frame.
Do not select scales, thresholds, or samples based on outcome.
"""
import argparse
import json
from pathlib import Path
from collections import Counter
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from analyze_bbs_rail_validation import read, presence, similarity, key
from build_bbs_rail_validation import DOCS, CONTEXT, CROSS
from analyze_hwi_landscape_mixing import panel, support

SCALES=("k2_t50","k1_t50","k5_t50","k2_t30","k2_t70")
TARGETS=("difference","low","high")
PRIMARY="k2_t50"

def build_frame():
    det={(tuple(r["cell"]),r["year"]):presence(r)
         for r in read("bbs_cell_incidences.json.gz")["rows"]}
    rows=[]
    for r in read("bbs_landscape_frame.json.gz")["rows"]:
        row=dict(r,edge=key(r["edge"]),block=tuple(r["block"]))
        if all((c,r["year"]) in det for c in row["edge"]):
            a,b=(det[c,r["year"]] for c in row["edge"])
            low,high=(similarity(a[g],b[g]) for g in ("low","high"))
            if low is not None and high is not None:
                row.update(bbs_low=low,bbs_high=high,bbs_difference=low-high)
        rows.append(row)
    d=pd.DataFrame(rows)
    assert len(d)==1611 and d.bbs_difference.notna().sum()==546
    return d

def join(d,cells,scale):
    rows=[]
    for r in d.to_dict("records"):
        a,b=(cells[c]["metrics"][scale] for c in r["edge"])
        if any(x is None or x["valid_fraction"]<.5 for x in (a,b)):continue
        p,q=a["forest_fraction"],b["forest_fraction"]
        z1,z2=a["edge_excess"],b["edge_excess"]
        r.update(mean_binary_tree=(p+q)/2,gap_binary_tree=abs(p-q),
                 binary_mix=2*(p*(1-p)+q*(1-q)),
                 mean_edge_excess=(z1+z2)/2,gap_edge_excess=abs(z1-z2),
                 mean_largest=(a["largest_patch_fraction_of_valid"]+
                               b["largest_patch_fraction_of_valid"])/2,
                 gap_largest=abs(a["largest_patch_fraction_of_valid"]-
                                 b["largest_patch_fraction_of_valid"]))
        rows.append(r)
    if not rows:return d.iloc[0:0].copy()
    f=pd.DataFrame(rows)
    assert (f.groupby("edge").size()==3).all()
    return f

def fit(d,kind,modifier,q,primary):
    qa=support(d)
    # Retain original stringent global contrast gate. BBS is a sensitivity only.
    gate=20 if kind=="photo_global" else 2
    if qa["pairs"]<30 or qa["informative_blocks"]<5 or min(qa["varying_crossing_blocks"])<gate:
        return dict(status="insufficient support",support=qa)
    lo,mid,hi=q
    if not hi>lo:return dict(status="zero IQR",support=qa)
    d=d.copy()
    d["z"]=(d[modifier]-mid)/(hi-lo)
    d["az"]=d.z*d[CROSS[0]]
    d["iz"]=d.z*d[CROSS[1]]
    targets=[("bbs" if kind=="bbs" else "photo")+"_"+g for g in TARGETS]
    ctl=CONTEXT+["mean_binary_tree","gap_binary_tree","binary_mix"]
    gap="gap_edge_excess" if modifier=="mean_edge_excess" else "gap_largest"
    base=panel(d,ctl,CROSS,targets,
               lambda m:{k:m[0,j]-m[1,j] for j,k in enumerate(TARGETS)})
    def transform(m):
        out={}
        for j,k in enumerate(TARGETS):
            v=m[0,j]-m[1,j];s=m[2,j]-m[3,j]
            out.update({k+"_at_q25":v+s*(lo-mid)/(hi-lo),
                        k+"_at_q75":v+s*(hi-mid)/(hi-lo),
                        k+"_interaction_per_IQR":s,
                        k+"_active_slope":m[2,j],
                        k+"_inactive_slope":m[3,j]})
        return out
    mod=panel(d,ctl+["z",gap],CROSS+["az","iz"],targets,transform)
    # More forest can have more boundary. Control for composition-specific
    # rail effects as well, not merely composition main effects.
    d["amix"]=d.binary_mix*d[CROSS[0]]
    d["imix"]=d.binary_mix*d[CROSS[1]]
    d["atree"]=d.mean_binary_tree*d[CROSS[0]]
    d["itree"]=d.mean_binary_tree*d[CROSS[1]]
    strict=panel(d,ctl+["z",gap,"amix","imix","atree","itree"],
                 CROSS+["az","iz"],targets,transform)
    return dict(support=qa,baseline=base,moderation=mod,composition_interactions=strict,
                modifier_quartiles=q.tolist(),primary=primary,
                observed_range=[float(d[modifier].min()),float(d[modifier].max())])

def run(path,out):
    raw=json.loads(path.read_text())
    assert raw["frame_blob"]=="886c81db3b174ecbdbb83b19625fea49bda10c2c"
    cells={tuple(x["cell"]):x for x in raw["rows"]}
    d=build_frame()
    assert set(cells)=={c for e in d.edge for c in e}
    results={}
    for scale in SCALES:
        f=join(d,cells,scale)
        qa=support(f)
        results[scale]=dict(support=qa,models={})
        if not len(f):continue
        for modifier in ("mean_edge_excess","mean_largest"):
            q=np.quantile(f.loc[f.year.eq(2023),modifier],[.25,.5,.75])
            b=f[f.bbs_difference.notna()].copy()
            results[scale]["models"][modifier]={kind:fit(p,kind,modifier,q,
                scale==PRIMARY and modifier=="mean_edge_excess" and kind=="photo_global")
                for kind,p in (("photo_global",f),("photo_bbs",b),("bbs",b))}
    res=dict(source_sha256=raw["source_sha256"],
             primary="k2_t50 mean_edge_excess global photo, strict composition-interaction model",
             limitations="Historical coarse consensus configuration, not local rail verge. Exploratory; BBS shared geography. Support gates fixed before extraction. No interpretation of unsupported comparisons.",results=results)
    out.parent.mkdir(parents=True,exist_ok=True)
    out.write_text(json.dumps(res,indent=2,allow_nan=False))
    main=results[PRIMARY]
    print(json.dumps({"primary_support":main["support"],"primary":main["models"].get("mean_edge_excess")},allow_nan=False),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("metrics",type=Path)
    p.add_argument("output",type=Path)
    with threadpool_limits(limits=1):run(**{"path":p.parse_args().metrics,"out":p.parse_args().output})
