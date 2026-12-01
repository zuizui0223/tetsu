#!/usr/bin/env python3
"""Frozen spatial prediction comparison for measured HWI crossing habitat."""
import argparse, collections, hashlib, json, math, zipfile
from pathlib import Path
import numpy as np

FRAME_SHA="808f304ca21276b6c0f76d8ee4ed802d68a7b2088f7e099c8ff72e0f5f5b5f6f"
YEARS=("2023","2024","2025")
CATS=("active_normal","inactive_normal")
ALPHA=.01
NBOOT=1999
SEED=20261201
MIN_ROWS=100
MIN_BLOCKS=20

def read_zip(p,digest,member):
    if len(digest)!=64 or hashlib.sha256(p.read_bytes()).hexdigest()!=digest:raise ValueError("Source ZIP hash mismatch")
    with zipfile.ZipFile(p) as z:
        names=[n for n in z.namelist() if n.rsplit("/",1)[-1]==member]
        if len(names)!=1:raise ValueError("Unexpected ZIP member")
        return json.loads(z.read(names[0]))
def key(r):return tuple(sorted((tuple(r["a"]),tuple(r["b"]))))
def block(r):return (r["continent"],tuple(r["block"]))
def prepare(f,g):
    if f["version"]!="frozen-hwi-537-model-frame-v1" or f["n"]!=537:raise ValueError("Wrong original frame")
    if g["version"]!="macro-hwi-point-scoped-crossing-edge-v2":raise ValueError("Wrong measurement")
    ff={y:{key(r):r for r in f["years"][y]} for y in YEARS}
    gg={key(r):r for r in g["rows"]}
    if len(gg)!=537 or any(len(v)!=537 or set(v)!=set(gg) for v in ff.values()):raise ValueError("Frame keys changed")
    fields=tuple(f["model_fields"])
    if len(fields)!=len(set(fields)) or not all("cross_"+c in fields for c in CATS):raise ValueError("Original predictor schema changed")
    nodes={}
    for k in gg:
        r=ff["2025"][k]
        for y in YEARS:
            if block(ff[y][k])!=block(r):raise ValueError("Year block changed")
        for n in k:
            if n in nodes and nodes[n]!=block(r):raise ValueError("Endpoint shared across blocks")
            nodes[n]=block(r)
    if len(set(nodes.values()))!=72:raise ValueError("Original block count changed")
    base=tuple(x for x in fields if x not in {"cross_"+c for c in CATS})
    m1=fields+tuple("log_cross_count_"+c for c in CATS)
    ctx=m1+tuple(q+"_"+c for c in CATS for q in ("forest","open","built","log_selected"))
    m2=ctx+tuple(q+"_"+c for c in CATS for q in ("natural_edge","dependent_edge"))
    models={"M0":base,"M1":m1,"M1context":ctx,"M2":m2}
    rows=[]
    for k,r in gg.items():
        extras={};ok=True
        for c in CATS:
            v=r["status"][c];count=int(v["n_crossing"])
            if count<0 or any((ff[y][k]["cross_"+c]>0)!=(count>0) for y in YEARS):raise ValueError("Crossing indicator replay failure")
            if not v.get("complete_raster",False):
                ok=False;continue
            m=v.get("measurement")
            n=v["n_selected"]
            if count==0:
                if m is not None or n!=0:raise ValueError("No-crossing state inconsistent")
                forest=opening=built=natural=dependent=0.
            else:
                if m is None or not 1<=n<=min(3,count):raise ValueError("Missing positive crossing measurement")
                a,b=m["all_open"],m["natural_open"]
                forest,opening,built,natural,dependent=a["forest_available"],a["open_center"],a["built_center"],b["any_edge"],a["any_edge"]-b["any_edge"]
                if not all(-1e-12<=x<=1+1e-12 for x in (forest,opening,built,natural,dependent)) or natural+dependent>forest+1e-12:raise ValueError("Invalid habitat fractions")
            extras.update({"log_cross_count_"+c:math.log1p(count),"forest_"+c:forest,"open_"+c:opening,"built_"+c:built,"log_selected_"+c:math.log1p(n),"natural_edge_"+c:natural,"dependent_edge_"+c:dependent})
        if not ok:continue
        ys=[];xx=[]
        for y in YEARS:
            z=ff[y][k];ys.append(-float(z["difference_jaccard"]))
            xx.append({**{f:float(z[f]) for f in fields},**extras})
        rows.append({"block":block(ff["2025"][k]),"continent":ff["2025"][k]["continent"],"y":ys,"x":xx,"cross_active":int(r["status"]["active_normal"]["n_crossing"]>0)})
    by=collections.defaultdict(set)
    for r in rows:by[r["block"]].add(r["cross_active"])
    support={"boundaries":len(rows),"blocks":len(by),"active_varying_blocks":sum(len(v)>1 for v in by.values())}
    reported=g["raster_support"]
    if g["status"]=="measured":
        for k,j in (("boundaries","complete_boundaries"),("blocks","blocks"),("active_varying_blocks","active_varying_blocks")):
            if support[k]!=reported[j]:raise ValueError("Raster support replay failure")
    return rows,models,support

def matrices(rows,fields,years):
    X=np.array([[np.mean([r["x"][y][k] for y in years]) for k in fields] for r in rows],float)
    Y=np.array([np.mean([r["y"][y] for y in years]) for r in rows],float)
    if not np.isfinite(X).all() or not np.isfinite(Y).all():raise ValueError("Nonfinite model row")
    return X,Y

def train_predict(X,y,Xt,groups):
    counts=collections.Counter(groups)
    w=np.array([1/counts[k] for k in groups],float);w/=w.sum()
    mu=w@X
    sd=np.sqrt(w@((X-mu)**2))
    valid=sd>1e-10
    A=(X[:,valid]-mu[valid])/sd[valid]
    B=(Xt[:,valid]-mu[valid])/sd[valid]
    y0=float(w@y)
    beta=np.linalg.solve((A*w[:,None]).T@A+ALPHA*np.eye(A.shape[1]),A.T@(w*(y-y0)))
    return y0+B@beta

def percentile(x):return [float(v) for v in np.quantile(x,[.025,.975])]
def evaluate(rows,models,scheme,train_years,test_years):
    groups=[r["block"] for r in rows];cont=[r["continent"] for r in rows]
    labels=groups if scheme=="spatial" else cont
    folds=sorted(set(labels));names=list(models)
    actual=matrices(rows,models["M0"],test_years)[1]
    loss={m:np.full(len(rows),np.nan) for m in names}
    train_blocks=[]
    for fold in folds:
        it=[i for i,k in enumerate(labels) if k==fold];ir=[i for i,k in enumerate(labels) if k!=fold]
        tr=[rows[i] for i in ir];te=[rows[i] for i in it];gb=[r["block"] for r in tr]
        n,G=len(tr),len(set(gb));train_blocks.append(G)
        if n<MIN_ROWS or G<MIN_BLOCKS:return {"status":"insufficient_train_support","fold":str(fold),"train_rows":n,"train_blocks":G}
        if set(gb)&{r["block"] for r in te}:raise ValueError("Train/test block leakage")
        for m,fields in models.items():
            X,y=matrices(tr,fields,train_years);Xt,yt=matrices(te,fields,test_years)
            pred=train_predict(X,y,Xt,gb)
            loss[m][it]=(yt-pred)**2
    if not all(np.isfinite(v).all() for v in loss.values()):raise ValueError("Incomplete held-out losses")
    blocks=sorted(set(groups));idx={b:[i for i,k in enumerate(groups) if k==b] for b in blocks}
    v={m:np.array([np.mean(loss[m][ix]) for ix in idx.values()]) for m in names}
    means={m:float(z.mean()) for m,z in v.items()}
    rng=np.random.default_rng(SEED)
    sample=rng.integers(0,len(blocks),size=(NBOOT,len(blocks)))
    pairs={}
    for a,b in (("M0","M1"),("M1","M1context"),("M1context","M2"),("M1","M2")):
        d=v[a]-v[b];mu=float(d.mean())
        pairs[a+"_to_"+b]={"delta_mse":mu,"relative_improvement":mu/means[a] if means[a]>0 else None,
                             "block_bootstrap95":percentile(d[sample].mean(axis=1)),
                             "block_signs":[int((d>1e-12).sum()),int((d< -1e-12).sum()),int((abs(d)<=1e-12).sum())]}
    by_cont={}
    for c in sorted(set(cont)):
        ks=[i for i,b in enumerate(blocks) if b[0]==c]
        by_cont[c]={"blocks":len(ks),"boundaries":sum(x==c for x in cont),"mse":{m:float(z[ks].mean()) for m,z in v.items()}}
    return {"status":"estimated","n":len(rows),"blocks":len(blocks),"folds":len(folds),
            "min_train_blocks":min(train_blocks),"mse":means,"comparisons":pairs,"continents":by_cont,
            "block_losses":[{"continent":b[0],"mse":{m:float(v[m][i]) for m in names}} for i,b in enumerate(blocks)]}

def selftest():
    X=np.array([[0.,1.],[1.,1.],[2.,1.],[3.,1.]])
    y=np.array([1.,3.,5.,7.]);p=train_predict(X,y,X,["a","a","b","b"])
    assert np.max(abs(p-y))<.1
    p=train_predict(X[:,1:],y,X[:,1:],["a","a","b","b"])
    assert np.allclose(p,4.)
    print("weighted ridge synthetic tests passed",flush=True)
def main():
    p=argparse.ArgumentParser()
    for k in ("frame","measurement","out"):p.add_argument("--"+k,type=Path)
    p.add_argument("--measurement-sha")
    p.add_argument("--self-test",action="store_true")
    a=p.parse_args();selftest()
    if a.self_test:return
    f=read_zip(a.frame,FRAME_SHA,"frozen_hwi_537_frame.json")
    g=read_zip(a.measurement,a.measurement_sha,"hwi_point_scoped_crossing_edge.json")
    if g["status"]!="measured":
        out={"version":"hwi-crossing-habitat-prediction-v1","status":"measurement gate failed; no model fit","geometry_support":g["geometry_support"],"raster_support":g["raster_support"]}
    else:
        rows,models,support=prepare(f,g)
        if support["boundaries"]<MIN_ROWS or support["active_varying_blocks"]<MIN_BLOCKS:raise ValueError("Frozen measurement gate failed")
        spatial=evaluate(rows,models,"spatial",(0,1,2),(0,1,2))
        forward=evaluate(rows,models,"spatial",(0,1),(2,))
        continental=evaluate(rows,models,"continent",(0,1,2),(0,1,2))
        result=[spatial,forward,continental]
        name="M1context_to_M2"
        gate=all(x["status"]=="estimated" for x in result) and spatial["comparisons"][name]["block_bootstrap95"][0]>0 and all(x["comparisons"][name]["delta_mse"]>0 for x in result)
        out={"version":"hwi-crossing-habitat-prediction-v1","status":"estimated" if all(x["status"]=="estimated" for x in result) else "incomplete prediction support",
             "support":support,"model_fields":models,"alpha":ALPHA,"spatial":spatial,"forward_2025":forward,"continent":continental,
             "robust_increment_gate":bool(gate)}
    out.update(frame_sha256=FRAME_SHA,measurement_sha256=a.measurement_sha,
        limits=["Original same 537 candidate boundaries and same taxa, not independent biological replication",
                "Prediction of guild similarity difference, not actual mobility, habitat use or causality",
                "Sparse crossing-site geometry; 2021 cover and 2026 map, no operation dates",
                "Block bootstrap of held-out losses is approximate, model training overlaps across folds"])
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,allow_nan=False,indent=2))
    for label in ("spatial","forward_2025","continent"):
        if label in out:out[label].pop("block_losses",None)
    print(json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
