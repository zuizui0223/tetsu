"""Reproduce forest-composition moderation of railway HWI contrasts.

Uses archived 537-boundary photo frame and the 182-boundary BBS intersection.
Mixing potential is not observed forest-edge length, fragmentation or connectivity.
Run: python scripts/analyze_hwi_landscape_mixing.py
"""
import hashlib
import json
import numpy as np
import pandas as pd
from scipy.stats import t
from threadpoolctl import threadpool_limits
from collections import Counter
from analyze_bbs_rail_validation import read, presence, similarity, key, estimate
from build_bbs_rail_validation import DOCS, CONTEXT, CROSS

RESULT=DOCS/"hwi_landscape_mixing_moderation_results.json"

def blob(p):
    b=p.read_bytes()
    return hashlib.sha1(f"blob {len(b)}\0".encode()+b).hexdigest()

def support(d):
    one=d[d.year.eq(2023)]
    sizes=one.groupby("block").size()
    return dict(pairs=len(one),blocks=len(sizes),informative_blocks=int((sizes>1).sum()),
        varying_crossing_blocks=[int((one.groupby("block")[k].nunique()>1).sum()) for k in CROSS])

def panel(d,controls,terms,targets,transform):
    groups=[b for b,n in d[d.year.eq(2023)].groupby("block").size().items() if n>1]
    def fit(x):
        m=estimate(x,controls,terms,targets)
        return None if m is None else transform(m)
    full=fit(d)
    if full is None:return dict(status="rank deficient",support=support(d))
    loo=[fit(d[d.block.map(lambda v:v!=g)]) for g in groups]
    def interval(k,v):
        if len(groups)<3 or any(x is None for x in loo):return None
        s=np.array([x[k] for x in loo])
        se=np.sqrt((len(s)-1)*np.mean((s-s.mean())**2))
        margin=t.ppf(.975,len(s)-1)*se
        return [float(v),float(v-margin),float(v+margin)]
    return dict(support=support(d),estimable_deletions=sum(x is not None for x in loo),
                estimates={k:interval(k,v) for k,v in full.items()})

def run():
    saved=json.loads(RESULT.read_text())
    for k,f in (("frame","bbs_landscape_frame.json.gz"),("counts","bbs_cell_incidences.json.gz"),
                ("measured_edge","butterfly_measured_edge_prediction.json")):
        assert blob(DOCS/f)==saved["input_sha"][k]
    det={(tuple(r["cell"]),r["year"]):presence(r)
         for r in read("bbs_cell_incidences.json.gz")["rows"]}
    records=[]
    for r in read("bbs_landscape_frame.json.gz")["rows"]:
        row=dict(r,edge=key(r["edge"]),block=tuple(r["block"]))
        m=r["mean_tree_consensus_fullcell"];g=r["diff_tree_consensus_fullcell"]
        p,q=m-g/2,m+g/2
        assert -1e-8<=p<=q<=1+1e-8
        row["mix"]=2*(p*(1-p)+q*(1-q))
        if all((c,r["year"]) in det for c in row["edge"]):
            a,b=(det[c,r["year"]] for c in row["edge"])
            low,high=(similarity(a[g],b[g]) for g in ("low","high"))
            if low is not None and high is not None:
                row.update(bbs_low=low,bbs_high=high,bbs_difference=low-high)
        records.append(row)
    d=pd.DataFrame(records)
    b=d[d.bbs_difference.notna()].copy()
    assert (len(d),len(b))==(1611,546)
    source={"mix":"mix","tree":"mean_tree_consensus_fullcell"}
    quartiles={k:np.quantile(d.loc[d.year.eq(2023),v],[.25,.5,.75]) for k,v in source.items()}
    def model(data,kind,modifier):
        data=data.copy();q=quartiles[modifier];s=q[2]-q[0]
        data["z"]=(data[source[modifier]]-q[1])/s
        data["az"]=data.z*data[CROSS[0]];data["iz"]=data.z*data[CROSS[1]]
        targets=[kind+"_difference",kind+"_low",kind+"_high"]
        baseline=panel(data,CONTEXT,CROSS,targets,
            lambda m:{k:m[0,j]-m[1,j] for j,k in enumerate(targets)})
        def transform(m):
            out={}
            for j,k in enumerate(targets):
                v=m[0,j]-m[1,j];slope=m[2,j]-m[3,j]
                out.update({k+"_at_q25":v+slope*(q[0]-q[1])/s,
                            k+"_at_q75":v+slope*(q[2]-q[1])/s,
                            k+"_interaction_per_IQR":slope,
                            k+"_active_slope":m[2,j],
                            k+"_inactive_slope":m[3,j]})
            return out
        mod=panel(data,CONTEXT+(["z"] if modifier=="mix" else []),CROSS+["az","iz"],targets,transform)
        return dict(baseline=baseline,moderation=mod)
    out={"global_photo":model(d,"photo","mix"),"bbs_photo":model(b,"photo","mix"),
         "bbs":model(b,"bbs","mix"),"linear_tree_global":model(d,"photo","tree"),
         "linear_tree_bbs":model(b,"bbs","tree")}
    child=json.loads((DOCS/"butterfly_measured_edge_prediction.json").read_text())["cell_counts"]
    parents=Counter(tuple(c//2 for c in r["cell"]) for r in child)
    assert len(child)==197 and len(parents)==134
    for name,data in (("global",d),("bbs",b)):
        for n in (1,4):
            sub=data[data.edge.map(lambda e:all(parents[c]>=n for c in e))]
            assert support(sub)=={k:v for k,v in saved["measured_support"][name+"_"+str(n)].items() if k!="combos"}
    for name,v in out.items():
        for kind in ("baseline","moderation"):
            assert v[kind]["support"]=={k:x for k,x in saved[name][kind]["support"].items() if k!="combos"}
            for k,est in v[kind]["estimates"].items():
                np.testing.assert_allclose(est[0],saved[name][kind]["estimates"][k][0],atol=1e-8,rtol=0)
    print(json.dumps(out,indent=2,allow_nan=False))

if __name__=="__main__":
    with threadpool_limits(limits=1):run()
