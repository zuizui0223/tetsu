#!/usr/bin/env python3
"""Out-of-block conditional prediction, no new raw observation scan."""
import argparse,json,math,sys
from collections import Counter,defaultdict
from pathlib import Path
import numpy as np
import analyze_common_functional_panel as c
import analyze_common_selection_audit as audit
from analyze_world_railstatus_disturbance_traits import attach
R=c.road
Y=c.YEARS
CONTEXT=("tree_consensus_fullcell","log1p_1000_times_original_2020_builtup_fraction","bio1")
LAM=(.01,.1,1.)
PRIMARY=.1
BOOT=3999
SEED=20261201

def fields(road):
    return tuple(road if f==R.DENSITY else f for f in R.GEO+R.CORE+R.CLIMATE+R.EXTRA+(R.b.BIO,))

def key(r):return (r["continent"],r["block"])
def annual_data(rows,road):
    f=fields(road)
    if len(f)!=len(set(f)):raise ValueError("duplicate predictors")
    data={}
    for y in Y:
        g=defaultdict(list)
        for row in R.b.with_epoch([R.b.flexible(r) for r in rows[y]],2024):g[key(row)].append(row)
        data[y]={}
        for k,rr in g.items():
            rr=sorted(rr,key=lambda r:r["key"])
            if len(rr)<2:raise ValueError("singleton block")
            X=np.array([[r[v] for v in f] for r in rr],float)
            target=np.array([r["trait_value"] for r in rr],float)
            z=np.mean([[r[v] for v in CONTEXT] for r in rr],axis=0)
            if not np.isfinite(X).all() or not np.isfinite(target).all() or not np.isfinite(z).all():raise ValueError("nonfinite data")
            data[y][k]=(X-X.mean(axis=0),target-target.mean(),z,tuple(r["key"] for r in rr))
    if set(data[Y[0]])!=set(data[Y[1]]):raise ValueError("year block drift")
    for k,a in data[Y[0]].items():
        b=data[Y[1]][k]
        if a[3]!=b[3] or not np.allclose(a[2],b[2],rtol=0,atol=1e-10):raise ValueError("static geography/context drift")
    return f,data

def design(x,z,mu,sd,indices,chosen):
    if not chosen:return x
    zz=(z-mu)/sd
    return np.column_stack([x]+[x[:,indices]*zz[j] for j in chosen])

def prepare(data,train,indices,chosen):
    z=np.array([data[k][2] for k in train])
    mu=z.mean(axis=0);sd=z.std(axis=0);sd[sd<1e-12]=1.
    X=[];ys=[];ws=[]
    for k in train:
        x,y,v,_=data[k];X.append(design(x,v,mu,sd,indices,chosen));ys.append(y)
        ws.append(np.full(len(y),1/(len(train)*len(y))))
    A=np.concatenate(X);b=np.concatenate(ys);w=np.concatenate(ws)
    scale=np.sqrt((w[:,None]*A*A).sum(axis=0));keep=scale>1e-10
    if not np.all(keep[indices]):raise ValueError("training exposure has zero variation")
    Z=A[:,keep]/scale[keep]
    M=Z.T@(w[:,None]*Z);v=Z.T@(w*b)
    return mu,sd,keep,scale,M,v

def predict(fit,lam,test,indices,chosen):
    mu,sd,keep,scale,M,v=fit
    coef=np.zeros(len(keep))
    coef[keep]=np.linalg.solve(M+lam*np.eye(len(v)),v)/scale[keep]
    x,y,z,_=test
    yhat=design(x,z,mu,sd,indices,chosen)@coef
    return float(np.mean((y-yhat)**2)),coef

def boot_summary(a,b):
    a=np.asarray(a);b=np.asarray(b)
    if np.mean(a)<=1e-20:raise ValueError("zero benchmark error")
    gain=1-b.mean()/a.mean()
    rng=np.random.default_rng(SEED)
    ii=rng.integers(0,len(a),size=(BOOT,len(a)))
    denom=a[ii].mean(axis=1);valid=denom>1e-20
    qs=np.quantile(1-b[ii][valid].mean(axis=1)/denom[valid],[.025,.975])
    return {"baseline_mse":float(a.mean()),"context_mse":float(b.mean()),"relative_gain":float(gain),
            "fixed_fold_loss_resampling_range95":qs.tolist(),"blocks_improved":int(np.sum(b<a)),"n_blocks":len(a)}

def cv(rows,road,contrast):
    f,data=annual_data(rows,road)
    blocks=sorted(data[Y[0]])
    n=sum(len(v[1]) for v in data[Y[0]].values())
    out={"n_cells":n,"n_blocks":len(blocks),"continents":dict(Counter(r["continent"] for r in rows[Y[0]])),
         "road_term":road,"contrast":contrast,"context_fields":list(CONTEXT),"ridge_lambdas":list(LAM)}
    if len(blocks)<20 or n<100:return dict(out,status="not_estimable")
    idx=np.array([f.index(x) for x in (R.b.ACTIVE,R.b.INACTIVE,road)])
    models={"base":(),"all_context":(0,1,2),"tree_only":(0,),"built_only":(1,),"temperature_only":(2,)}
    modes=[(a,b) for a in Y for b in Y]
    losses={}; slopes={}
    # Each test block excluded in BOTH years from its fitted model. Training uses one year.
    for train_year in Y:
        for hold in blocks:
            train=[k for k in blocks if k!=hold]
            for name,chosen in models.items():
                fit=prepare(data[train_year],train,idx,chosen)
                for lam in LAM:
                    if name not in ("base","all_context") and lam!=PRIMARY:continue
                    for test_year in Y:
                        loss,coef=predict(fit,lam,data[test_year][hold],idx,chosen)
                        losses[(train_year,test_year,hold,name,lam)]=loss
                        if name=="all_context" and lam==PRIMARY and train_year==test_year:
                            z=data[test_year][hold][2];mu,sd=fit[:2]
                            es=coef[idx].copy()
                            for i,j in enumerate(chosen):es+=coef[len(f)+3*i:len(f)+3*(i+1)]*(z[j]-mu[j])/sd[j]
                            slopes[(train_year,hold)]=float(es[0]-es[2 if contrast=="active_minus_road" else 1])
    results={}
    for name in models:
        if name=="base":continue
        for lam in LAM:
            if name!="all_context" and lam!=PRIMARY:continue
            def arr(m,mode):
                return [np.mean([losses[(a,b,k,m,lam)] for a,b in modes if (a==b)==(mode=="spatial")]) for k in blocks]
            s={"spatial":boot_summary(arr("base","spatial"),arr(name,"spatial")),
               "spatiotemporal":boot_summary(arr("base","spatiotemporal"),arr(name,"spatiotemporal"))}
            for a,b in modes:
                s[a+"_to_"+b]=boot_summary([losses[(a,b,k,"base",lam)] for k in blocks],
                                             [losses[(a,b,k,name,lam)] for k in blocks])
            results[name+"_"+str(lam)]=s
    out.update(status="estimated",comparisons=results,heldout_block_contrasts=[
        {"continent":k[0],"block":k[1],"context":data[Y[0]][k][2].tolist(),"n_cells":len(data[Y[0]][k][1]),
         "predicted_contrast":float(np.mean([slopes[(y,k)] for y in Y]))} for k in blocks])
    out["decision"]={"primary_spatial_positive":results["all_context_0.1"]["spatial"]["relative_gain"]>0,
                     "primary_spatiotemporal_positive":results["all_context_0.1"]["spatiotemporal"]["relative_gain"]>0,
                     "primary_both_years_positive":all(results["all_context_0.1"][y+"_to_"+y]["relative_gain"]>0 for y in Y),
                     "spatial_all_penalties_positive":all(results["all_context_"+str(l)]["spatial"]["relative_gain"]>0 for l in LAM)}
    return out

def brief(q):
    return {k:v for k,v in q.items() if k!="heldout_block_contrasts"}

def selftest():
    x=np.array([[1.,2.,3.],[-1.,-2.,-3.]])
    z=np.array([1.,2.,3.]);mu=np.zeros(3);sd=np.ones(3)
    q=design(x,z,mu,sd,np.array([0,1,2]),(1,))
    assert q.shape==(2,6) and np.allclose(q[:,3:],2*x)
    assert boot_summary([1,2],[.5,1])["relative_gain"]==.5

def plantbird():
    p=argparse.ArgumentParser()
    for k in ("design","birds","bird-result","plants","butterflies","previous","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();selftest();d,b,br,pl,bu,prev=map(c.read,(a.design,a.birds,a.bird_result,a.plants,a.butterflies,a.previous))
    if prev["version"]!="tetsu-common-functional-panel-v1":raise ValueError("prior artifact wrong")
    for k in ("design","birds","bird_result","plants","butterflies"):
        if c.digest(getattr(a,k))!=prev["source_sha256"][k]:raise ValueError("source drift "+k)
    pm={y:c.index(pl["grids"][y]) for y in Y};em={y:c.index(bu["grids"]["200000"][y]) for y in Y}
    c.verify_plant(d,pm)
    old=c.bird.fit(d,b)
    audit.compare(br["earlier_mean"],old["earlier_mean"])
    full={"height":{},"open":{}}
    for y in Y:
        full["height"][y]=[dict(c.baseline(r),**c.trait_summary(pm[y][tuple(r["key"])]["target_full"],c.AXES["height"],.5)) for r in d["years"][y]]
        full["open"][y]=c.bird.join_year(d["years"][y],b["years"][y])[0]
        if any(len(full[x][y])!=369 for x in full):raise ValueError("native support drift")
    selected=audit.selection(d,pm,b["years"],em,.25)
    sel=audit.local(c.index(full["open"][Y[0]]),selected["edge_coverage"])
    if len(sel)!=227:raise ValueError("retained geography drift")
    chosen={key(r) for r in full["open"][Y[0]] if r["key"] in sel}
    out={}
    for axis in full:
        z=cv(full[axis],R.VECTOR,"active_minus_road")
        # Predicted slope contrast averaged over blocks, not actual group-specific fit.
        g=z.get("heldout_block_contrasts",[])
        vals={str(i):[v["predicted_contrast"] for v in g if ((v["continent"],tuple(v["block"]) if isinstance(v["block"],list) else v["block"]) in chosen)==i] for i in (True,False)}
        z["predicted_group_contrast"]={k:{"n_blocks":len(v),"mean":float(np.mean(v)) if v else None} for k,v in vals.items()}
        out[axis]=z
        print(json.dumps({axis:brief(z)},allow_nan=False),flush=True)
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps({"version":"context-transfer-plantbird-v1","results":out,"source_sha256":{k:c.digest(getattr(a,k)) for k in ("design","birds","bird_result","plants","butterflies","previous")}},allow_nan=False))

def butterfly():
    # Replay original native-sample extractor from pinned previous branch.
    import analyze_world_railstatus_butterfly_edge_annual as old
    def poparg(k):
        i=sys.argv.index(k);v=sys.argv[i+1];del sys.argv[i:i+2];return Path(v)
    reference=poparg("--reference");output=poparg("--context-out")
    ref=c.read(reference)
    if ref["version"]!="railstatus-butterfly-host-wing-joint-v1":raise ValueError("wrong previous result")
    refs={(p["width"],p["land"],p["coverage"]):p["primary"] for p in ref["panels"]}
    order=iter((w,l,g) for w in (100000,200000) for l in (.8,.5) for g in (.25,.5,.8))
    selected={(100000,.8,.25),(100000,.8,.5),(200000,.8,.25)}
    results={}
    def hook(base,maps,gate,prior):
        panel=next(order);w,l,g=panel
        if gate!=g:raise ValueError("panel order drift")
        if panel not in selected:return {"skipped":True}
        native={y:attach([r for r in base if r["key"] in maps[y]],maps[y],"edge_affinity",gate) for y in old.YEARS}
        old.verify_model(old.estimate(native["2025"])[0],prior["primary"])
        orig,common=old.compare_years(native)
        expected=refs[panel]
        if orig["n_common"]!=expected["n_common"]:raise ValueError("native butterfly support drift")
        audit.compare(expected["earlier_mean"],orig["earlier_mean"])
        z=cv({y:common[y] for y in Y},R.DENSITY,"active_minus_inactive")
        z["native_replay"]=orig["earlier_mean"]
        label=f"{w}_{l}_{g}";results[label]=z
        print(json.dumps({label:brief(z)},allow_nan=False),flush=True)
        return {"primary":orig}
    old.evaluate=hook
    old.main()
    if len(results)!=len(selected):raise ValueError("missing required panel")
    output.parent.mkdir(parents=True,exist_ok=True);output.write_text(json.dumps({"version":"context-transfer-butterfly-v1","results":results,"reference_sha256":c.digest(reference)},allow_nan=False))
if __name__=="__main__":
    mode=sys.argv.pop(1);selftest()
    if mode=="plantbird":plantbird()
    elif mode=="butterfly":butterfly()
    else:raise ValueError("expected plantbird or butterfly")
