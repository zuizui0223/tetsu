"""Global multi-lag distance decay using new snapshot and old rail tensors.
Fixed cells and within-block <=600km; fixed observer-split guild gates.
No discovery of new geographical regions or outcome-dependent lag cutoff.
"""
import argparse,json,math
from pathlib import Path
from collections import Counter,defaultdict
import numpy as np
from scipy.stats import t
from threadpoolctl import threadpool_limits
from analyze_hwi_centre_state_annual_bridge import load,FRAME_SHA,YEARS,CATS,key,summ
from analyze_hwi_rail_axial_orientation import direction,endpoint_fit,DIST,ALIGN
from analyze_bbs_axial_decay_robustness import AXIAL_SHA,ENV,DA,ENV_DIFF,ENV_MOD,candidates,augment

def to_rows(s,lookup):
    rows=[]
    for y in YEARS:
        for r in s["pairs"][y]:
            a,b=key(r)
            v=[]
            for g in ("low_HWI","high_HWI"):
                z=r["guilds"][g]["split_similarity"]
                v.append((z["01"]["jaccard"]+z["10"]["jaccard"])/2)
            rows.append(dict(a=a,b=b,block=tuple(r["block"]),year=int(y),low=v[0],high=v[1],difference=v[0]-v[1],**direction(a,b,lookup)))
    assert len(rows)==s["common_pairs"]*3
    return rows

def model(rows,fields,minimum_blocks=20):
    one=[r for r in rows if r["year"]==2023]
    ans={"pairs":len(one),"blocks":len({r["block"] for r in one}),"cells":len({r[k] for r in one for k in ("a","b")}),
         "continents":dict(Counter(r["block"][0] for r in one))}
    if len(one)<100 or ans["blocks"]<minimum_blocks:
        return dict(ans,status="insufficient support")
    contrasts={"distance":{"log_dist":math.log(2)}}
    if all(k in fields for k in DA):
        contrasts.update(active_decay={DA[0]:math.log(2)},inactive_decay={DA[1]:math.log(2)},
            status_decay_difference={DA[0]:math.log(2),DA[1]:-math.log(2)})
    ans["effects"]={}
    for target in ("difference","low","high"):
        rr=[endpoint_fit([r for r in rows if r["year"]==int(y)],fields,target) for y in YEARS]
        if any(r is None for r in rr):
            ans["effects"][target]={"status":"rank deficient"};continue
        keys=rr[0][2];assert all(r[2]==keys for r in rr)
        z={}
        for name,w in contrasts.items():
            c=np.array([w.get(f,0.) for f in fields])
            v=np.array([c@r[0] for r in rr]);score=np.stack([r[1]@c for r in rr])
            lev=[]
            for r in rr:
                q=c/r[5];u=r[4]@q
                p=np.einsum("i,bij,j->b",u,r[3],u)/float(q@u)
                assert abs(p.sum()-1)<1e-8
                lev.append([int((p>1e-8).sum()),float(1/(p@p))])
            n=min(x[0] for x in lev)
            if n<minimum_blocks:
                z[name]={"status":"insufficient contrast information","information":lev};continue
            d=summ(v,score,keys);h=t.ppf(.975,n-1)*d["se"]
            z[name]={**d,"interval95":[d["estimate"]-h,d["estimate"]+h],"information":lev}
        ans["effects"][target]=z
    return ans

def run(frame,axial,scan,out):
    f=load(frame,FRAME_SHA,"frozen_hwi_537_frame.json")
    g=load(axial,AXIAL_SHA,"rail_axial_orientation.json")
    s=json.loads(scan.read_text())
    assert s["version"]=="november-hwi-multilag-v1" and s["frame_sha256"]==g["frame_sha256"]==FRAME_SHA
    lookup={tuple(r["cell"]):r["status"] for r in g["rows"]}
    env={k:candidates(f["years"][YEARS[0]],k)[0] for k in ENV}
    rows=augment(to_rows(s,lookup),lookup,env)
    one=[r for r in rows if r["year"]==2023]
    sub=[r for r in rows if r["env_complete"]]
    # Means of endpoint properties absorbed by endpoint FE. Only distance
    # interactions retained; omit constant availability structurally.
    mods=tuple("dist_"+k+"_"+c for k in ("coh","log_km","avail") for c in CATS
               if k!="avail" or len({r["avail_"+c] for r in one})>1)
    base=DIST+ALIGN+DA
    designs={"distance":(rows,DIST),"orientation":(rows,base),"rail_context":(rows,base+mods),
             "common_env_baseline":(sub,base+mods),"environment_adjusted":(sub,base+mods+ENV_DIFF+ENV_MOD)}
    ans={"method":"Fixed original cells, common three-year pair support <=600km, November iNat observer-disjoint cross-half Jaccard. Endpoint FE within annual geographic blocks; equal block weights and cross-year clustered covariance, t critical with informative block count. New snapshot of same platform, not independent observation study. No raw species IDs; no causal or movement claims.",
         "scan_support":{k:v for k,v in s.items() if k!="pairs"},"distance_quantiles":np.quantile([r["km"] for r in one],[0,.25,.5,.75,1]).tolist() if one else [],
         "results":{k:model(r,fields) for k,(r,fields) in designs.items()}}
    out.parent.mkdir(parents=True,exist_ok=True)
    out.write_text(json.dumps(ans,indent=2,allow_nan=False))
    slim={k:v for k,v in ans.items() if k!="results"}
    slim["results"]={k:{**{a:b for a,b in v.items() if a!="effects"},"effects":{a:{b:{i:j for i,j in z.items() if i in ("estimate","interval95","information","status","annual")} if isinstance(z,dict) else z for b,z in d.items()} for a,d in v.get("effects",{}).items()}} for k,v in ans["results"].items()}
    print("GLOBAL_MULTILAG_RESULT "+json.dumps(slim,allow_nan=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("frame","axial","scan","out"):p.add_argument("--"+k,type=Path,required=True)
    with threadpool_limits(limits=1):run(**vars(p.parse_args()))
