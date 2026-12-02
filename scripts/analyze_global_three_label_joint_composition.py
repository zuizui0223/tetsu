#!/usr/bin/env python3
"""Post-result diagnostic: joint A/D/B length-share contrasts on exact prior support."""
import argparse,collections as C,json,math,sys
from pathlib import Path
import numpy as np
from scipy.stats import t as student_t
import analyze_global_three_label_landscape as old

A=old.SHARE
D="disused_fraction_total_normal"
U="unresolved_fraction_total_normal"
FIELDS=tuple(k for k in old.FIELDS if k not in (old.MIX,old.UNKNOWN))+(D,U)
SCALE=.10
FAMILY=12
MIN_RESID=.025
TERMS={"active_minus_disused":(1.,-1.),"disused_minus_abandoned":(0.,1.),
       "active_minus_abandoned":(1.,0.),"difference_of_steps":(1.,-2.)}

def shares(r):
    a=r[old.SHARE];u=(1-a)*r[old.UNKNOWN];d=(1-a-u)*r[old.MIX]
    ab=1-a-u-d
    if min(a,u,d,ab)<-1e-9 or max(a,u,d,ab)>1+1e-9:raise ValueError("Invalid mapped length composition")
    return dict(r,**{D:d,U:u})

def joint_effects(fa,fd):
    beta=np.array([fa[0],fd[0]],float)
    keys=sorted(fa[1])
    if keys!=sorted(fd[1]) or len(keys)<old.MIN_BLOCK:raise ValueError("Common cluster score support changed")
    scores=np.array([[fa[1][k],fd[1][k]] for k in keys])
    n=len(keys);cov=n/(n-1)*(scores.T@scores)
    q=student_t.ppf(.975,n-1);qf=student_t.ppf(1-.05/(2*FAMILY),n-1)
    ans={}
    for k,v in TERMS.items():
        h=np.array(v)*SCALE;est=float(h@beta);se=float(np.sqrt(max(0,h@cov@h)))
        ans[k]={"estimate_per_10pp_total_rail":est,"cluster_se":se,
                "interval95":[est-q*se,est+q*se],"family95_bonferroni_12":[est-qf*se,est+qf*se]}
    if abs(ans["active_minus_disused"]["estimate_per_10pp_total_rail"]+ans["disused_minus_abandoned"]["estimate_per_10pp_total_rail"]-ans["active_minus_abandoned"]["estimate_per_10pp_total_rail"])>1e-10:raise ValueError("Contrast identity")
    return ans,cov.tolist()

def composition(rows):
    # Exactly the previous within-block eligibility; never select blocks by outcome.
    rr,qa=old.varying(rows)
    if qa["n_cells"]<old.MIN_CELL or qa["n_blocks"]<old.MIN_BLOCK:return dict(qa,status="insufficient original support")
    rr=old.b.with_epoch([shares(r) for r in rr],2024)
    by=C.defaultdict(list)
    for i,r in enumerate(rr):by[r["continent"],r["block"]].append(i)
    w=np.array(old.b.block_weights(rr),float)
    X=np.array([[r[f] for f in FIELDS] for r in rr],float)
    if not np.isfinite(X).all() or not np.all(w>0) or len(set(FIELDS))!=len(FIELDS):raise ValueError("Invalid design")
    for ii in by.values():X[ii]-=np.average(X[ii],axis=0,weights=w[ii])
    X*=np.sqrt(w)[:,None]
    residual={}
    for k in (A,D):
        j=FIELDS.index(k);x=X[:,j];z=np.delete(X,j,axis=1)
        e=x-z@np.linalg.lstsq(z,x,rcond=1e-8)[0]
        residual[k]=float(np.sqrt(e@e/sum(w)))
    qa["adjusted_total_share_sd"]=residual
    qa["within_block_varying_counts"]={k:sum(np.ptp([rr[i][k] for i in ii])>=.025 for ii in by.values()) for k in (A,D)}
    if min(residual.values())<MIN_RESID or min(qa["within_block_varying_counts"].values())<old.MIN_BLOCK:
        return dict(qa,status="insufficient joint composition variation")
    fa=old.linear(rr,FIELDS,"trait_value",A);fd=old.linear(rr,FIELDS,"trait_value",D)
    if fa is None or fd is None:return dict(qa,status="insufficient rank")
    effects,cov=joint_effects(fa,fd)
    return dict(qa,status="estimated",effects=effects,coefficient_covariance_A_D=cov)

def panel(rows,src,axis,parts):
    base=old.enrich_mix(rows,parts)
    full=old.attach(base,src,axis,.5)
    half=[old.attach(base,src,axis,.5,side=j) for j in (0,1)]
    common=set.intersection(*({r["key"] for r in v} for v in [full,*half]))
    return dict(OLD_PANEL(rows,src,axis,parts),composition={
        "full":composition(full),
        "observer_split_common":{k:composition([r for r in v if r["key"] in common])
            for k,v in zip(("full","half0","half1"),[full,*half])}})

def compare(a,b,path=""):
    if isinstance(a,dict) and isinstance(b,dict):
        if set(a)!=set(b):raise ValueError("Prior replay keys changed: "+path)
        for k in a:compare(a[k],b[k],path+"/"+k)
    elif isinstance(a,list) and isinstance(b,list):
        if len(a)!=len(b):raise ValueError("Prior replay length changed: "+path)
        for i,(x,y) in enumerate(zip(a,b)):compare(x,y,path+"/"+str(i))
    elif isinstance(a,(float,int)) and not isinstance(a,bool) and isinstance(b,(float,int)) and not isinstance(b,bool):
        if not math.isclose(a,b,rel_tol=1e-7,abs_tol=1e-9):raise ValueError("Prior replay value changed: "+path)
    elif a!=b:raise ValueError("Prior replay changed: "+path)

def selftest():
    z=shares({old.SHARE:.5,old.UNKNOWN:.2,old.MIX:.75})
    assert abs(z[D]-.3)<1e-12 and abs(z[U]-.1)<1e-12
    fa=(3.,{i:.01*(i-10) for i in range(20)})
    fd=(1.,{i:.02*(i-10) for i in range(20)})
    out,cov=joint_effects(fa,fd)
    assert abs(out["difference_of_steps"]["estimate_per_10pp_total_rail"]-.1)<1e-12
    assert abs(out["active_minus_disused"]["estimate_per_10pp_total_rail"]-.2)<1e-12
    old.selftest()
    compare({"a":[1.,True]},{"a":[1.+1e-10,True]})

OLD_PANEL=old.panel

def main():
    p=argparse.ArgumentParser(add_help=False)
    p.add_argument("--previous-run",type=Path);p.add_argument("--self-test",action="store_true")
    a,rest=p.parse_known_args();selftest()
    if a.self_test:return
    if a.previous_run is None:raise ValueError("Previous exact result required")
    ref=json.loads(a.previous_run.read_text())
    if ref["version"]!="railstatus-three-label-landscape-association-v1":raise ValueError("Wrong previous run")
    outpath=Path(rest[rest.index("--out")+1])
    old.panel=panel
    sys.argv=[sys.argv[0],*rest]
    old.main()
    res=json.loads(outpath.read_text())
    clean=dict(res,panels=[{k:v for k,v in z.items() if k!="composition"} for z in res["panels"]])
    compare(clean,ref)
    # All legacy estimates, source identities and support counts must replay.
    res.update(version="railstatus-three-label-landscape-joint-composition-v1",
        exact_previous_result_replay=True,
        followup="Post-result diagnostic. 10pp of total mapped normal length exchanged between A/D/B at fixed total length and unresolved fraction; joint cluster covariance. Same previous support; >=.025 adjusted SD and >=20 blocks with >=.025 within-block range for each of A and D; no rescue of failed support.",
        family="Approximate Bonferroni for 4 planned contrasts x 3 axes at primary 100km scale; 200km and observer splits diagnostic, not independent confirmatory.",
        interpretation="No causal transition, time trajectory, actual train operation, physical removal, or equivalence claim. A-D minus D-B tests signed coefficient difference, not ratio of absolute effects. Different taxon supports; never compare raw coefficients between taxa.")
    outpath.write_text(json.dumps(res,allow_nan=False,indent=2))
    print(json.dumps({"joint_composition_panels":[{k:z[k] for k in ("width","group","trait","composition")} for z in res["panels"]],
                      "exact_previous_result_replay":True},allow_nan=False),flush=True)
if __name__=="__main__":main()
