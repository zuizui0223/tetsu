#!/usr/bin/env python3
"""Separate sample composition and refitting in the butterfly coverage candidate."""
import json,sys,math
from collections import Counter
from pathlib import Path
import numpy as np
import analyze_native_context_transfer as old
import analyze_native_transport_information as ti
Y=old.Y
P=.1
SEED=20261201
DRAWS=399
MODELS=("road","full","road_total_rail","road_inactive")
CONTRASTS={"rail_given_road":("road","full"),"status_split_given_road_total":("road_total_rail","full"),"active_given_road_inactive":("road_inactive","full")}
MODES=("spatial","spatiotemporal","2023_to_2023","2023_to_2024","2024_to_2023","2024_to_2024")
FRAMES=[]

def cv(rows,road,contrast):
    f,d=ti.data_total(rows,road)
    FRAMES.append((f,d,road))
    return {"status":"source_replayed","n_cells":sum(len(v[1]) for v in d[Y[0]].values()),"n_blocks":len(d[Y[0]])}

def cols_for(f,road):
    tr={"active":old.R.b.ACTIVE,"inactive":old.R.b.INACTIVE,"road":road,"total":ti.TOTAL}
    excluded=set(tr.values())|set(ti.OTHER)
    env=set(f)-excluded
    return {m:np.array([i for i,k in enumerate(f) if k in env|{tr[t] for t in ti.MODELS[m]}],int) for m in MODELS}

def subset(d,keys):
    out={y:{} for y in Y}
    for y in Y:
        for k,ii in keys.items():
            x,t,z,ids=d[y][k];a=x[ii];b=t[ii]
            out[y][k]=(a-a.mean(axis=0),b-b.mean(),z,tuple(ids[i] for i in ii))
    return out

def indices(d):
    return {k:np.arange(len(v[1])) for k,v in d[Y[0]].items()}

def strict_indices(d,s):
    full=indices(d);result={};err=0.
    if not set(s[Y[0]])<=set(d[Y[0]]):raise ValueError("strict block outside broad")
    for k,(_,_,_,ids) in s[Y[0]].items():
        m={v:i for i,v in enumerate(d[Y[0]][k][3])}
        if not set(ids)<=set(m):raise ValueError("strict cell outside broad")
        result[k]=np.array([m[v] for v in ids])
    check=subset(d,result)
    for y in Y:
        for k in result:
            a,b=check[y][k],s[y][k]
            if a[3]!=b[3]:raise ValueError("cell order drift")
            err=max(err,float(np.max(np.abs(a[0]-b[0]))),float(np.max(np.abs(a[1]-b[1]))))
    if err>1e-9:raise ValueError("same-cell response/design changed "+str(err))
    return result,err

def train(d,cols,lam):
    """Block-moment leave-one-block-out ridge. Each block has equal mass."""
    ks=sorted(d[Y[0]])
    if len(ks)<20:raise ValueError("insufficient blocks")
    out={}
    for y in Y:
        for m,ii in cols.items():
            grams=[];rhs=[]
            for k in ks:
                x,t,_,_=d[y][k];a=x[:,ii]
                grams.append(a.T@a/len(t));rhs.append(a.T@t/len(t))
            grams=np.array(grams);rhs=np.array(rhs)
            G=grams.sum(axis=0);b=rhs.sum(axis=0)
            for i,k in enumerate(ks):
                M=(G-grams[i])/(len(ks)-1);v=(b-rhs[i])/(len(ks)-1)
                sd=np.sqrt(np.maximum(0.,np.diag(M)));keep=sd>1e-10
                Z=M[np.ix_(keep,keep)]/sd[keep,None]/sd[None,keep]
                cf=np.zeros(len(ii))
                cf[keep]=np.linalg.solve(Z+lam*np.eye(len(Z)),v[keep]/sd[keep])/sd[keep]
                out[y,k,m]=cf
    return out

def evaluate(d,cols,coeff):
    ks=sorted(d[Y[0]]);loss={}
    for a in Y:
        for b in Y:
            for k in ks:
                x,t,_,_=d[b][k]
                for m,ii in cols.items():
                    e=t-x[:,ii]@coeff[a,k,m]
                    loss[a,b,k,m]=float(np.mean(e*e))
    return ks,loss

def arr(ks,loss,m,mode):
    ab=[(a,b) for a in Y for b in Y if (a==b if mode=="spatial" else a!=b if mode=="spatiotemporal" else mode==a+"_to_"+b)]
    return np.array([np.mean([loss[a,b,k,m] for a,b in ab]) for k in ks])

def summarize(e,bootstrap=True):
    ks,loss=e;out={}
    for name,(a,b) in CONTRASTS.items():
        out[name]={}
        for mode in MODES:
            u,v=arr(ks,loss,a,mode),arr(ks,loss,b,mode)
            z={"gain":float(1-v.mean()/u.mean()),"baseline_mse":float(u.mean()),"candidate_mse":float(v.mean())}
            if bootstrap:z.update(range95=old.boot_summary(u,v)["fixed_fold_loss_resampling_range95"],blocks_improved=int((v<u).sum()))
            out[name][mode]=z
    return out

def simple(e):
    return {k:{m:v["gain"] for m,v in x.items()} for k,x in summarize(e,False).items()}

def describe(d,ss):
    full=indices(d);ks=set(ss)
    a=Counter(k[0] for k in ks);b=Counter(k[0] for k in full)
    n=Counter();ret=Counter();drop=Counter()
    for k,ii in full.items():n[k[0]]+=len(ii)
    for k,ii in ss.items():ret[k[0]]+=len(ii)
    for k,ii in full.items():drop[k[0]]+=len(ii)-(len(ss[k]) if k in ss else 0)
    return {"broad_cells":sum(n.values()),"strict_cells":sum(ret.values()),"broad_blocks":len(full),"strict_blocks":len(ss),
            "excluded_in_removed_blocks":sum(len(ii) for k,ii in full.items() if k not in ks),
            "excluded_inside_retained_blocks":sum(len(ii)-len(ss[k]) for k,ii in full.items() if k in ks),
            "broad_by_continent":dict(n),"strict_by_continent":dict(ret),"excluded_by_continent":dict(drop),
            "broad_blocks_by_continent":dict(b),"strict_blocks_by_continent":dict(a)}

def random_summary(vals,actual):
    a=np.array(vals)
    return {"mean":float(a.mean()),"quantiles_025_25_50_75_975":np.quantile(a,[.025,.25,.5,.75,.975]).tolist(),
            "fraction_positive":float((a>0).mean()),"fraction_at_least_observed":float((a>=actual).mean()),"observed":actual,"draws":len(a)}

def audit(f,d,s,road,reference):
    ss,err=strict_indices(d,s)
    g=describe(d,ss);print(json.dumps({"identity_and_geography":dict(g,max_centered_X_y_error=err)}),flush=True)
    if (g["broad_cells"],g["strict_cells"],g["broad_blocks"],g["strict_blocks"])!=(686,513,64,42):raise ValueError("support drift")
    ii=indices(d);cols=cols_for(f,road)
    selections={"all":ii,"blocks_only":{k:v for k,v in ii.items() if k in ss},
                "cells_only":{k:ss.get(k,v) for k,v in ii.items()},"strict":ss}
    sets={name:subset(d,v) for name,v in selections.items()}
    base=train(d,cols,P)
    fixed={name:evaluate(v,cols,base) for name,v in sets.items()}
    refit={name:evaluate(v,cols,train(v,cols,P)) for name,v in sets.items()}
    expected={"all":reference["results"]["100000_0.8_0.25"],"strict":reference["results"]["100000_0.8_0.5"]}
    sums={name:summarize(v) for name,v in refit.items()}
    replay=0.
    for name,z in expected.items():
        m=z["primary_no_other_urban_rail"]["mse"]
        for model in MODELS:
            for mode in MODES:
                a=float(arr(*refit[name],model,mode).mean());b=m[model][str(P)][mode]
                replay=max(replay,abs(a-b))
    if replay>1e-12:raise ValueError("prior heldout MSE replay mismatch "+str(replay))
    fx={name:summarize(v) for name,v in fixed.items()}
    decomp={}
    for contrast in CONTRASTS:
        decomp[contrast]={}
        for mode in ("spatial","spatiotemporal"):
            A,B,C,D=[fx[k][contrast][mode]["gain"] for k in ("all","blocks_only","cells_only","strict")]
            final=sums["strict"][contrast][mode]["gain"]
            block=.5*((B-A)+(D-C));cell=.5*((C-A)+(D-B));fit=final-D
            if abs(final-A-block-cell-fit)>1e-12:raise ValueError("arithmetic decomposition")
            decomp[contrast][mode]={"total_change":final-A,"block_selection":block,"within_block_selection":cell,"refit":fit}
    print(json.dumps({"replay_max_abs_mse":replay,"refitted":sums,"broad_trained":fx,"decomposition":decomp},allow_nan=False),flush=True)
    # Exact per-block sample counts retained; all outcomes remain same data.
    rng=np.random.default_rng(SEED)
    random={kind:{c:{m:[] for m in ("spatial","spatiotemporal")} for c in CONTRASTS} for kind in ("fixed","refit")}
    for _ in range(DRAWS):
        keys={k:np.sort(rng.choice(len(ii[k]),len(v),replace=False)) for k,v in sorted(ss.items())}
        q=subset(d,keys)
        for kind,e in (("fixed",evaluate(q,cols,base)),("refit",evaluate(q,cols,train(q,cols,P)))):
            z=simple(e)
            for c in CONTRASTS:
                for m in ("spatial","spatiotemporal"):random[kind][c][m].append(z[c][m])
    null={kind:{c:{m:random_summary(v,(fx if kind=="fixed" else sums)["strict"][c][m]["gain"]) for m,v in modes.items()} for c,modes in z.items()} for kind,z in random.items()}
    print(json.dumps({"random_summary":null},allow_nan=False),flush=True)
    return {"version":"butterfly-coverage-selection-v1","geography":g,"same_cell_identity_max_error":err,"replay_max_abs_mse":replay,
            "refitted":sums,"broad_trained":fx,"decomposition":decomp,"random_summary":null,"random_gains":random,
            "limits":"Retrospective composition/refit diagnostic. Block-matched random subsets and loss resampling are descriptive, not randomized causal tests or independent validation. Coverage gate selects cells, not species within a retained CWM. Centering changes with subset; fixed broad training excludes the entire test block."}

def selftest():
    f=("x",)
    d={y:{("a",i):(np.array([[-1.],[1.]]),np.array([-3.,3.]),np.zeros(3),((i,0),(i,1))) for i in range(20)} for y in Y}
    cf=train(d,{"road":np.array([0])},.1)
    for v in cf.values():assert abs(v[0]-3/1.1)<1e-12

def main():
    selftest()
    def poparg(k):
        i=sys.argv.index(k);p=Path(sys.argv[i+1]);del sys.argv[i:i+2];return p
    ref=poparg("--transport-reference");out=poparg("--selection-out")
    reference=json.loads(ref.read_text())
    if reference["version"]!="native-transport-information-butterfly-v1":raise ValueError("wrong reference")
    old.cv=cv
    old.butterfly()
    if len(FRAMES)!=3:raise ValueError("missing source panels")
    f,d,road=FRAMES[0];f2,s,road2=FRAMES[1]
    if f!=f2 or road!=road2:raise ValueError("different predictor fields")
    result=audit(f,d,s,road,reference)
    result["transport_reference_sha256"]=old.c.digest(ref)
    out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(result,allow_nan=False))
if __name__=="__main__":main()
