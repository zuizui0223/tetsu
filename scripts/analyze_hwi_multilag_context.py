"""Separate generic regional distance decay from mapped adjacent crossings.
Same original endpoints, same region, common years. Nonadjacent pairs are
a distance baseline, NOT railway-free controls. No causal movement claim.
"""
import argparse,json,math
from pathlib import Path
from collections import defaultdict
import numpy as np
from scipy.stats import t
from threadpoolctl import threadpool_limits
from analyze_hwi_centre_state_annual_bridge import load,FRAME_SHA,key,YEARS,CROSS,summ
from analyze_hwi_rail_axial_orientation import bbs_rows,endpoint_fit,DIST
from analyze_bbs_axial_decay_robustness import candidates,exact_gap,ENV

EXTRA=("adjacent",*CROSS)
ENVGAP=tuple("gap_"+k for k in ENV)
ENVMOD=tuple("dist_"+k for k in ENVGAP)
def build(rows,f):
    ref={key(r):r for r in f["years"]["2025"]}
    env={k:candidates(f["years"]["2025"],k)[0] for k in ENV}
    out=[];qa=defaultdict(set)
    for r in rows:
        k=key(r);a,b=k
        if "block" in r:r=dict(r,block=tuple(r["block"]),a=a,b=b)
        isadj=sum(abs(x-y) for x,y in zip(a,b))==1
        if isadj and k not in ref:
            qa["extra_adjacent_excluded"].add(k);continue
        assert (k in ref)==isadj
        z=dict(r,adjacent=float(isadj))
        for c in CROSS:z[c]=float(ref[k][c]) if isadj else 0.
        for v in ENV:
            gap=exact_gap(a,b,env[v])
            if gap is None:break
            z["gap_"+v]=gap;z["dist_gap_"+v]=gap*z["log_dist"]
        if any(k not in z for k in ENVGAP):
            qa["ambiguous_environment_gap_excluded"].add((a,b));continue
        qa["adjacent" if isadj else "nonadjacent"].add(k);out.append(z)
    groups=defaultdict(list)
    for r in out:groups[key(r)].append(r)
    assert all(len(v)==3 for v in groups.values())
    return out,{k:len(v) for k,v in qa.items()}

def evaluate(rows,fields,terms):
    one=[r for r in rows if r["year"]==2023]
    out={"pairs":len(one),"blocks":len({r["block"] for r in one}),
         "cells":len({r[k] for r in one for k in ("a","b")})}
    if len(one)<100 or out["blocks"]<8:return dict(out,status="insufficient support")
    out["effects"]={}
    for target in ("low","high","difference"):
        fs=[endpoint_fit([r for r in rows if r["year"]==int(y)],fields,target) for y in YEARS]
        if any(q is None for q in fs):
            out["effects"][target]={"status":"rank deficient"};continue
        keys=fs[0][2];assert all(q[2]==keys for q in fs)
        z={}
        for name,w in terms.items():
            c=np.array([w.get(k,0.) for k in fields]);vals=np.array([c@q[0] for q in fs]);scores=np.stack([q[1]@c for q in fs])
            info=[]
            for q in fs:
                u=c/q[5];v=q[4]@u
                lev=np.einsum("i,bij,j->b",v,q[3],v)/float(u@v)
                assert abs(lev.sum()-1)<1e-8
                info.append([int((lev>1e-8).sum()),float(1/(lev@lev))])
            if min(q[0] for q in info)<8:
                z[name]={"status":"insufficient contrast information","information":info};continue
            e=summ(vals,scores,keys);h=t.ppf(.975,min(q[0] for q in info)-1)*e["se"]
            e.update(t_interval95=[e["estimate"]-h,e["estimate"]+h],information=info)
            z[name]=e
        out["effects"][target]=z
    return out

def run(frame,replay,out,bbs_only=False):
    f=load(frame,FRAME_SHA,"frozen_hwi_537_frame.json")
    if bbs_only:raw=bbs_rows();label="BBS"
    else:
        d=json.loads(replay.read_text())
        assert d["version"]=="global-hwi-multilag-replay-v1" and d["original_guild_year_entries_replayed"]==3222
        raw=[r for y in YEARS for r in d["years"][y]];label="global_photo"
    rows,qa=build(raw,f)
    one=[r for r in rows if r["year"]==2023]
    assert qa["adjacent"]==(182 if bbs_only else 537)
    assert all(r["adjacent"]==1 or all(r[k]==0 for k in CROSS) for r in one)
    adj=[r for r in rows if r["adjacent"]==1]
    non=[r for r in rows if r["adjacent"]==0]
    decay={"distance_doubling":{"log_dist":math.log(2)}}
    terms={**decay,"active_crossing":{CROSS[0]:1.},"inactive_crossing":{CROSS[1]:1.},"status_difference":{CROSS[0]:1.,CROSS[1]:-1.},"adjacent_offset":{"adjacent":1.}}
    c={k:v for k,v in terms.items() if k!="adjacent_offset"}
    designs={"nonadjacent_baseline":evaluate(non,DIST+ENVGAP+ENVMOD,decay),
             "joint_distance":evaluate(rows,DIST+EXTRA,terms),
             "joint_environment":evaluate(rows,DIST+ENVGAP+ENVMOD+EXTRA,terms),
             "adjacent_only_environment":evaluate(adj,DIST+ENVGAP+ENVMOD+CROSS,c)}
    ans={"source":label,"method":"Fixed original cells and blocks; same all-year pairs <=600km. Exclude additional adjacent edges outside the original frame; do not code them as nonadjacent. Nonadjacent pairs are NOT no-rail controls. Joint endpoint FE with geographic bearing, log distance, adjacent indicator, original adjacent crossing flags, environmental gaps and distance interactions. Equal block weights, annual covariance, informative-block t intervals. Nonadjacent-only distance estimates descriptive; no extrapolation claim. Association not causal corridor or individual movement.",
         "support":qa,"eligible_pairs":len(one),"distance_ranges":{k:[min(r["km"] for r in z),max(r["km"] for r in z)] if z else None for k,z in (("adjacent",[r for r in one if r["adjacent"]]),("nonadjacent",[r for r in one if not r["adjacent"]]))},
         "models":designs}
    out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(ans,indent=2,allow_nan=False))
    print("MULTILAG_CONTEXT "+json.dumps(ans,allow_nan=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--frame",type=Path,required=True);p.add_argument("--replay",type=Path);p.add_argument("--out",type=Path,required=True);p.add_argument("--bbs-only",action="store_true")
    with threadpool_limits(limits=1):run(**vars(p.parse_args()))
