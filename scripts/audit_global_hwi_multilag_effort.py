"""Fixed global 1867-pair robustness: original survey effort and distance shape.

Use authenticated original observer-half counts to reconstruct the exact
published symmetric effort covariates at every endpoint, including new pairs.
No new occurrence rescan. Separate block and endpoint FE, and a fixed
quadratic log-distance sensitivity. Retain original endpoint FE design.
"""
import argparse,json,math
from collections import defaultdict
from pathlib import Path
import numpy as np
from scipy.stats import t
from threadpoolctl import threadpool_limits
from analyze_hwi_centre_state_annual_bridge import load,FRAME_SHA,YEARS,CROSS,summ,key
from analyze_hwi_rail_axial_orientation import DIST,endpoint_fit
from analyze_hwi_multilag_context import build,EXTRA,ENVGAP,ENVMOD
from audit_bbs_multilag_fixed_effect_bridge import block_fit,estimate,describe
from analyze_world_railstatus_observer_split_connectivity import symmetric_effort,EFF_PAIR
MULTI_SHA="20561230f5eacfb4d477ea9453d69eac7726b289a45562ac164e6b147999ec52"
GUILD_SHA="27c3547c272415fd1c2837225fbab6f38c501c694dc7ff3ee8eec427821133e2"
FULL23_SHA="129513c8a95924d606680d60118c8f547910a05eb7c9d6c3738a9ca46dd5b34a"
FULL25_SHA="c6d17580aabe0e32faab1405853cefeaa7f9857ca7c665adbd5b09d6bdc453fc"
GUILDS=("low_HWI","high_HWI")
MEAN=tuple(k for k in EFF_PAIR if k.startswith("mean_"))
GAP=tuple(k for k in EFF_PAIR if k.startswith("diff_"))
EFF_GAP=GAP+tuple(f"g{i}_"+k for i in (0,1) for k in GAP)
EFF_MEAN=MEAN+tuple(f"g{i}_"+k for i in (0,1) for k in MEAN)
BASE=DIST+ENVGAP+ENVMOD+EXTRA
QUAD=("log_dist2","north_dist2","diagonal_dist2")

def counts_lookup(rows,ref,group=None):
    z={}
    for r in rows:
        p=key(r)
        if p not in ref:continue
        q=r if group is None else r["guilds"][group]
        # Source endpoints stored in original order; use a/b, not sorted key.
        for c in ("a","b"):
            k=tuple(r[c]);v=q["split_counts_"+c]
            assert len(v)==2 and all(len(x)==3 for x in v)
            assert z.setdefault(k,v)==v,("inconsistent split count",k,group)
    assert len(z)==498
    return z

def enrich(rows,f,old,full):
    reference={y:{key(r):r for r in f["years"][y]} for y in YEARS}
    maps={}
    for y in YEARS:
        maps[int(y)]=[counts_lookup(full[y],reference[y])]+[counts_lookup(old["pairs"][y],reference[y],g) for g in GUILDS]
    checks=0
    for r in rows:
        a,b=r["a"],r["b"]
        for i,m in enumerate(maps[r["year"]]):
            pre="" if i==0 else f"g{i-1}_"
            r.update({pre+k:v for k,v in symmetric_effort(m[a],m[b]).items()})
        if r["adjacent"]:
            z=reference[str(r["year"])][(a,b)]
            for k in EFF_GAP+EFF_MEAN:
                assert abs(r[k]-z[k])<1e-10,(k,r[k],z[k])
                checks+=1
        l=r["log_dist"]**2
        r.update(log_dist2=l,north_dist2=l*r["north_axis"],diagonal_dist2=l*r["diagonal_axis"])
    return checks

def run(frame,multilag,guild,annual,split,out):
    f=load(frame,FRAME_SHA,"frozen_hwi_537_frame.json")
    old=load(guild,GUILD_SHA,"bird_avonet_guilds.json")
    d=load(multilag,MULTI_SHA,"global_hwi_multilag_pairs.json")
    prior=load(multilag,MULTI_SHA,"global_hwi_multilag_context.json")
    p23=load(annual,FULL23_SHA,"observer_annual_beta.json")
    p25=load(split,FULL25_SHA,"observer_split_beta.json")
    assert all(q["obs_sha256"]==old["obs_sha256"] and q["taxa_sha256"]==old["taxa_sha256"] and q["split_seed"]==old["split_seed"] for q in (p23,p25))
    full={y:p23["pairs"][y]["birds"] for y in YEARS[:2]}
    full["2025"]=p25["pairs"]["200000"]["birds"]
    rows,qa=build([r for y in YEARS for r in d["years"][y]],f)
    assert qa=={"adjacent":537,"nonadjacent":1330,"ambiguous_environment_gap_excluded":21}
    n=enrich(rows,f,old,full)
    assert n==537*3*18
    # Means are additive in endpoints; exactly absorbed by endpoint FE.
    # Only the original nonadditive absolute gaps are added there.
    models=[("block_base",block_fit,BASE),("endpoint_base",endpoint_fit,BASE),
         ("block_effort",block_fit,BASE+EFF_GAP+EFF_MEAN),
         ("endpoint_effort",endpoint_fit,BASE+EFF_GAP),
         ("endpoint_effort_quadratic",endpoint_fit,BASE+EFF_GAP+QUAD)]
    ans={"method":"Fixed global 1867 pair-year panel. Reconstruct original symmetric observer/observation/species-count covariates from authenticated full and guild split counts; replay all original 537 boundary-years exactly. Block FE includes mean and gap effort terms; endpoint FE absorbs additive means, retains nonadditive gap terms. Fixed quadratic log-distance and azimuth interactions, not tuned. Same annual score covariance, small-block t intervals. Model sensitivities, not causal decomposition.",
         "support":qa,"original_effort_values_replayed":n,"results":{},"paired_changes":{}}
    fits={}
    for name,fun,fields in models:
        z={}
        for target in ("low","high","difference"):
            a=estimate(rows,fields,target,fun)
            if a is None:z[target]={"status":"rank deficient"};continue
            if name=="endpoint_base":
                p=prior["models"]["joint_environment"]["effects"][target]["status_difference"]
                assert abs(float(a[0].mean())-p["estimate"])<1e-10
                np.testing.assert_allclose(summ(a[0],a[1],a[2])["annual_covariance"],p["annual_covariance"],rtol=0,atol=1e-10)
            z[target]=describe(*a)
            fits[name,target]=a
        ans["results"][name]=z
    for x,y in (("block_base","endpoint_base"),("block_base","block_effort"),
                ("endpoint_base","endpoint_effort"),("endpoint_effort","endpoint_effort_quadratic")):
        k=y+"_minus_"+x;ans["paired_changes"][k]={}
        for target in ("low","high","difference"):
            a=fits.get((x,target));b=fits.get((y,target))
            if a is None or b is None:ans["paired_changes"][k][target]={"status":"unavailable"};continue
            assert a[2]==b[2]
            info=[[min(u[0],v[0]),min(u[1],v[1])] for u,v in zip(a[3],b[3])]
            ans["paired_changes"][k][target]=describe(b[0]-a[0],b[1]-a[1],a[2],info)
    out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(ans,indent=2,allow_nan=False))
    def trim(x):
        return {k:v for k,v in x.items() if k in ("estimate","t_interval95","annual","information","status")}
    slim={k:v for k,v in ans.items() if k not in ("results","paired_changes")}
    for k in ("results","paired_changes"):slim[k]={n:{g:trim(v) for g,v in z.items()} for n,z in ans[k].items()}
    print("GLOBAL_EFFORT_RESULT "+json.dumps(slim,allow_nan=False),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("frame","multilag","guild","annual","split","out"):p.add_argument("--"+k,type=Path,required=True)
    with threadpool_limits(limits=1):run(**vars(p.parse_args()))
