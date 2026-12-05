"""Bridge BBS multi-lag status contrasts: block FE versus endpoint FE.

Keep exactly 699 pairs, same predictors and annual targets; isolate the
change in fixed-effect projection rather than search new trait groups.
"""
import argparse,json,math
from collections import defaultdict
from pathlib import Path
import numpy as np
from scipy.stats import t
from threadpoolctl import threadpool_limits
from analyze_hwi_centre_state_annual_bridge import load,FRAME_SHA,YEARS,CROSS,summ
from analyze_hwi_rail_axial_orientation import bbs_rows,endpoint_fit,DIST
from analyze_hwi_multilag_context import build,EXTRA,ENVGAP,ENVMOD

BBS_SHA="4b999f1d00dde43767992046065471a92a84c2bc8aaab4e7cd14b6527fdde37e"

def block_fit(rows,fields,target):
    groups=defaultdict(list)
    for r in rows:groups[r["block"]].append(r)
    keys=sorted(groups);A=[];Y=[]
    for k in keys:
        rs=groups[k]
        X=np.array([[r[f] for f in fields]+[r[target]] for r in rs],float)
        X=(X-X.mean(axis=0))/np.sqrt(len(rs))
        A.append(X[:,:-1]);Y.append(X[:,-1])
    X=np.vstack(A);y=np.concatenate(Y);norm=np.linalg.norm(X,axis=0)
    if min(norm)<1e-9:return None
    Z=X/norm
    if np.linalg.matrix_rank(Z,tol=1e-8)<len(fields):return None
    gram=np.array([(a/norm).T@(a/norm) for a in A])
    xy=np.array([(a/norm).T@b for a,b in zip(A,Y)])
    inv=np.linalg.inv(gram.sum(axis=0));beta=inv@xy.sum(axis=0)
    score=(xy-np.einsum("bij,j->bi",gram,beta))@inv.T
    return beta/norm,score/norm,keys,gram,inv,norm

def estimate(rows,fields,target,fun):
    c=np.array([1. if k==CROSS[0] else -1. if k==CROSS[1] else 0. for k in fields])
    runs=[fun([r for r in rows if r["year"]==int(y)],fields,target) for y in YEARS]
    if any(r is None for r in runs):return None
    keys=runs[0][2]
    assert all(r[2]==keys for r in runs)
    vals=np.array([c@r[0] for r in runs]);score=np.stack([r[1]@c for r in runs])
    info=[]
    for r in runs:
        z=c/r[5];u=r[4]@z
        lev=np.einsum("i,bij,j->b",u,r[3],u)/float(z@u)
        assert abs(lev.sum()-1)<1e-8
        info.append([int((lev>1e-8).sum()),float(1/(lev@lev))])
    return vals,score,keys,info

def describe(v,s,k,info):
    a=summ(v,s,k)
    n=min(x[0] for x in info)
    if n<8:return {"status":"insufficient contrast information","information":info}
    h=t.ppf(.975,n-1)*a["se"]
    return {**a,"t_interval95":[a["estimate"]-h,a["estimate"]+h],"information":info}

def run(frame,prior,out):
    f=load(frame,FRAME_SHA,"frozen_hwi_537_frame.json")
    old=load(prior,BBS_SHA,"bbs_multilag_context.json")
    rows,qa=build(bbs_rows(),f)
    assert len(rows)==699*3 and qa=={"adjacent":182,"nonadjacent":517}
    ans={"method":"Fixed 699 BBS pairs and annual targets. Exact original endpoint FE multi-lag coefficients replayed. Compare identical regressors with block FE and endpoint FE. Same block-score covariance and paired score differences; t intervals using minimum informative-block count. No new biological hypothesis; cannot attribute between-model changes causally or interpret nonadjacent pairs as rail-free.",
        "support":qa,"results":{}}
    allruns={}
    for label,fields in (("distance",DIST+EXTRA),("environment",DIST+ENVGAP+ENVMOD+EXTRA)):
        res={}
        for target in ("low","high","difference"):
            a=estimate(rows,fields,target,block_fit)
            b=estimate(rows,fields,target,endpoint_fit)
            if a is None or b is None:res[target]={"status":"rank deficient"};continue
            assert a[2]==b[2]
            ref=old["models"]["joint_"+label]["effects"][target]["status_difference"]
            assert abs(float(b[0].mean())-ref["estimate"])<1e-10
            np.testing.assert_allclose(summ(b[0],b[1],b[2])["annual_covariance"],ref["annual_covariance"],atol=1e-10,rtol=0)
            c=[[min(x[0],y[0]),min(x[1],y[1])] for x,y in zip(a[3],b[3])]
            res[target]={"block_FE":describe(*a),"endpoint_FE":describe(*b),
                         "endpoint_minus_block":describe(b[0]-a[0],b[1]-a[1],a[2],c)}
            allruns[label,target,"block"]=a
            allruns[label,target,"endpoint"]=b
        ans["results"][label]=res
    changes={}
    for target in ("low","high","difference"):
        changes[target]={}
        for fe in ("block","endpoint"):
            a=allruns.get(("distance",target,fe));b=allruns.get(("environment",target,fe))
            if a is None or b is None:changes[target][fe]={"status":"unavailable"};continue
            assert a[2]==b[2]
            info=[[min(x[0],y[0]),min(x[1],y[1])] for x,y in zip(a[3],b[3])]
            changes[target][fe]=describe(b[0]-a[0],b[1]-a[1],a[2],info)
    ans["environment_minus_distance"]=changes
    out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(ans,indent=2,allow_nan=False))
    print("FE_BRIDGE "+json.dumps(ans,allow_nan=False),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("frame","prior","out"):p.add_argument("--"+k,type=Path,required=True)
    with threadpool_limits(limits=1):run(**vars(p.parse_args()))
