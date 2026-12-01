#!/usr/bin/env python3
"""Fixed native support transport increments, replaying prior additive model."""
import argparse,json,sys
from pathlib import Path
import numpy as np
import analyze_native_context_transfer as old

PANELS={"plantbird":("height","open"),"butterfly":("100000_0.8_0.25","100000_0.8_0.5","200000_0.8_0.25")}
SIZE={"height":(369,45),"open":(369,45),"100000_0.8_0.25":(686,64),"100000_0.8_0.5":(513,42),"200000_0.8_0.25":(384,58)}
MODELS=("E","R","T","F")
COMPS=(("E","F"),("R","F"),("E","T"),("T","F"),("E","R"))

def cv(rows,road,contrast,prior,label):
    fields,data=old.annual_data(rows,road);years=old.Y
    blocks=sorted(data[years[0]])
    n=sum(len(v[1]) for v in data[years[0]].values())
    if (n,len(blocks))!=SIZE[label]:raise ValueError("Frozen native support drift "+label)
    active_ix,inactive_ix,road_ix=(fields.index(k) for k in (old.R.b.ACTIVE,old.R.b.INACTIVE,road))
    excluded={active_ix,inactive_ix,road_ix}
    if len(excluded)!=3:raise ValueError("Focal predictors not distinct")
    e=set(range(len(fields)))-excluded
    modelsets={"E":e,"R":e|{road_ix},"T":e|{active_ix,inactive_ix},"F":set(range(len(fields)))}
    indices={k:np.array(sorted(v),dtype=int) for k,v in modelsets.items()}
    losses={};lam=.1
    for y in years:
        for k in blocks:
            train=[z for z in blocks if z!=k]
            if len(train)<20 or sum(len(data[y][z][1]) for z in train)<100:raise ValueError("Insufficient fixed training support")
            w=np.concatenate([np.full(len(data[y][z][1]),1/(len(train)*len(data[y][z][1]))) for z in train])
            X=np.concatenate([data[y][z][0] for z in train]);Y=np.concatenate([data[y][z][1] for z in train])
            for name,idx in indices.items():
                A=X[:,idx];s=np.sqrt((w[:,None]*A*A).sum(axis=0));keep=s>1e-10
                Z=A[:,keep]/s[keep]
                beta=np.linalg.solve(Z.T@(w[:,None]*Z)+lam*np.eye(Z.shape[1]),Z.T@(w*Y))/s[keep]
                for ty in years:
                    x,yy,_,_=data[ty][k]
                    pred=x[:,idx[keep]]@beta
                    losses[y,ty,k,name]=float(np.mean((yy-pred)**2))
    ref=prior["comparisons"]["all_context_0.1"]
    comparisons={}
    def loss(name,combos):
        return [np.mean([losses[y,t,k,name] for y,t in combos]) for k in blocks]
    pairs=[(y,t) for y in years for t in years]
    modes={"spatial":[(y,t) for y,t in pairs if y==t],"spatiotemporal":[(y,t) for y,t in pairs if y!=t]}
    modes.update({y+"_to_"+t:[(y,t)] for y,t in pairs})
    mse={}
    for mode,combos in modes.items():
        data0={name:loss(name,combos) for name in MODELS}
        mse[mode]={m:float(np.mean(v)) for m,v in data0.items()}
        if abs(mse[mode]["F"]-ref[mode]["baseline_mse"])>1e-10:raise ValueError("Prior additive loss replay failed: "+label+"/"+mode)
        comparisons[mode]={a+"_to_"+b:old.boot_summary(data0[a],data0[b]) for a,b in COMPS}
    decision={}
    for a,b in COMPS:
        k=a+"_to_"+b
        q=comparisons["spatial"][k]
        decision[k]=bool(q["relative_gain"]>0 and q["fixed_fold_loss_resampling_range95"][0]>0 and comparisons["spatiotemporal"][k]["relative_gain"]>0 and all(comparisons[y+"_to_"+y][k]["relative_gain"]>0 for y in years))
    return {"n_cells":n,"n_blocks":len(blocks),"road_term":road,"focal_terms":[fields[j] for j in (active_ix,inactive_ix,road_ix)],"prior_additive_mse_replayed":True,
            "model_fields":{k:[fields[j] for j in idx] for k,idx in indices.items()},
            "mse":mse,"comparisons":comparisons,"decision":decision}
def main():
    mode=sys.argv.pop(1)
    if mode not in PANELS:raise ValueError("Unexpected mode")
    def pop(k):
        j=sys.argv.index(k);v=sys.argv[j+1];del sys.argv[j:j+2];return Path(v)
    prior=old.c.read(pop("--prior-context"));out=pop("--increment-out")
    expected="context-transfer-plantbird-v1" if mode=="plantbird" else "context-transfer-butterfly-v1"
    if prior["version"]!=expected or set(prior["results"])!=set(PANELS[mode]):raise ValueError("Original context artifact differs")
    results={}
    # Extractor calls cv in fixed order; old extractor remains responsible for all source/trait checks.
    it=iter(PANELS[mode])
    def hook(rows,road,contrast):
        label=next(it);z=cv(rows,road,contrast,prior["results"][label],label);results[label]=z
        print(json.dumps({label:{"n_cells":z["n_cells"],"n_blocks":z["n_blocks"],"comparisons":{m:z["comparisons"][m] for m in ("spatial","spatiotemporal")},"decision":z["decision"]}},allow_nan=False),flush=True)
        # The original extraction wrapper needs status and (optional) heldout contrast.
        return {"status":"estimated","heldout_block_contrasts":[],"increment":z}
    old.cv=hook
    if mode=="plantbird":old.plantbird()
    else:old.butterfly()
    if set(results)!=set(PANELS[mode]):raise ValueError("Incomplete native panels")
    ans={"version":"native-focal-transport-increments-v1","mode":mode,"prior_additive_loss_replayed":True,"results":results,"limits":["Same native cells and observation system; retrospective prediction, not independent biological confirmation","Within-block centered traits, not absolute out-of-region abundance or movement","Road vector length vs road density differ by panel; not pooled","Fixed-fold loss intervals descriptive; no causal inference"]}
    out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(ans,allow_nan=False,indent=2))
if __name__=="__main__":main()
