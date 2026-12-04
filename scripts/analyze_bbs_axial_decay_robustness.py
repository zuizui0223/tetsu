"""Directional distance-decay robustness on authenticated existing rail tensors.

BBS endpoint FE: control distance-by-rail availability, axial coherence, rail
quantity and nonadditive pair environmental differences. No new observations.
A 45-degree quadrature is an orientation-specificity diagnostic, not a causal null.
"""
import argparse,json,math
from pathlib import Path
from collections import defaultdict,deque
import numpy as np
from scipy.stats import t
from threadpoolctl import threadpool_limits
from analyze_hwi_centre_state_annual_bridge import load,FRAME_SHA,YEARS,CATS,CROSS,key,fit,summ
from analyze_hwi_rail_axial_orientation import bbs_rows,endpoint_fit,centre,G,DIST,ALIGN
AXIAL_SHA="f0390036b3d431dbb2a2d80f610b0a26404a3d59de8be584d3c7511cd185c60a"
ENV=("bio1","tree_consensus_fullcell","log_road_density")
DA=tuple("dist_align_"+c for c in CATS)
QUAD=tuple("quad_"+c for c in CATS)
DQ=tuple("dist_"+k for k in QUAD)
MOD=tuple("dist_"+k+"_"+c for k in ("coh","avail","log_km") for c in CATS if (k,c)!=("avail","active_normal"))
ENV_DIFF=tuple("gap_"+k for k in ENV)
ENV_MOD=tuple("dist_"+k for k in ENV_DIFF)

def candidates(rows,field):
    """Exact means and absolute gaps determine unordered endpoint values.
    Propagate both possible assignments within each connected component.
    Never choose an orientation by the response or arbitrarily pick one.
    """
    graph=defaultdict(list)
    for r in rows:
        a,b=key(r);m=r["mean_"+field];d=r["diff_"+field]
        assert np.isfinite(m) and np.isfinite(d) and d>=-1e-10
        graph[a].append((b,m,max(d,0.)));graph[b].append((a,m,max(d,0.)))
    seen=set();res={};components=[]
    for a in sorted(graph):
        if a in seen:continue
        b,m,d=graph[a][0]
        opts=[]
        for x in (m-d/2,m+d/2):
            v={a:x};q=deque([a]);good=True
            while q:
                u=q.popleft()
                for w,m0,d0 in graph[u]:
                    y=2*m0-v[u]
                    if abs(abs(v[u]-y)-d0)>1e-8:good=False
                    if w in v:
                        if abs(v[w]-y)>1e-8:good=False
                    else:v[w]=y;q.append(w)
            if good and not any(max(abs(v[k]-z[k]) for k in v)<1e-8 for z in opts):opts.append(v)
        assert opts,"environment mean/gap inconsistent"
        seen.update(opts[0]);cid=len(components);components.append(opts)
        for k in opts[0]:res[k]=(cid,[z[k] for z in opts])
    assert len(res)==498
    return res,dict(components=len(components),ambiguous=sum(len(z)>1 for z in components),
                    unique_cells=sum(len(v[1])==1 for v in res.values()))

def exact_gap(a,b,lookup):
    i,x=lookup[a];j,y=lookup[b]
    vals=[abs(p-q) for p,q in (zip(x,y) if i==j else ((p,q) for p in x for q in y))]
    if max(vals)-min(vals)>1e-8:return None
    return float(np.mean(vals))

def augment(rows,lookup,env):
    result=[]
    for r in rows:
        z=dict(r)
        a,b=r["a"],r["b"]
        az,baz,_=G.inv(*centre(a),*centre(b))
        theta=np.deg2rad(2*np.array([az,baz]))
        for c in CATS:
            x,y=(lookup[v][c] for v in (a,b))
            quad=float(np.mean([v["sin2"]*np.cos(theta[i])-v["cos2"]*np.sin(theta[i]) for i,v in enumerate((x,y))]))
            z["quad_"+c]=quad
            z["dist_quad_"+c]=quad*z["log_dist"]
            z["dist_coh_"+c]=z["coh_"+c]*z["log_dist"]
            z["dist_avail_"+c]=z["avail_"+c]*z["log_dist"]
            z["dist_log_km_"+c]=float(np.mean([np.log1p(x["km"]),np.log1p(y["km"])]))*z["log_dist"]
        complete=True
        for k,m in env.items():
            gap=exact_gap(a,b,m)
            if gap is None:complete=False;continue
            z["gap_"+k]=gap;z["dist_gap_"+k]=gap*z["log_dist"]
        z["env_complete"]=complete
        result.append(z)
    return result

def estimate(rows,fields,targets):
    year=(2023,2024,2025)
    # Endpoint FE removes additive means, including coherence and availability
    # themselves. Interactions with distance remain identifiable.
    contrast={"distance":{"log_dist":math.log(2)},
       "active_decay":{DA[0]:math.log(2)},"inactive_decay":{DA[1]:math.log(2)},
       "status_decay_difference":{DA[0]:math.log(2),DA[1]:-math.log(2)}}
    if all(k in fields for k in DQ):
        contrast["quadrature_status_decay_difference"]={DQ[0]:math.log(2),DQ[1]:-math.log(2)}
    out={}
    for target in targets:
        rr=[endpoint_fit([r for r in rows if r["year"]==y],fields,target) for y in year]
        if any(r is None for r in rr):out[target]={"status":"rank deficient"};continue
        keys=rr[0][2];assert all(r[2]==keys for r in rr)
        z={}
        for name,w in contrast.items():
            c=np.array([w.get(k,0.) for k in fields])
            v=np.array([c@r[0] for r in rr]);s=np.stack([r[1]@c for r in rr])
            lev=[]
            for r in rr:
                q=c/r[5];u=r[4]@q
                p=np.einsum("i,bij,j->b",u,r[3],u)/float(q@u)
                assert abs(p.sum()-1)<1e-8
                lev.append([int((p>1e-8).sum()),float(1/(p@p))])
            if min(x[0] for x in lev)<8:
                z[name]={"status":"insufficient information","information":lev};continue
            z[name]=summ(v,s,keys)
            h=t.ppf(.975,len(keys)-1)*z[name]["se"]
            z[name]["t_interval95"]=[z[name]["estimate"]-h,z[name]["estimate"]+h]
            z[name]["information"]=lev
            # Exact block deletions, same fixed fields, not independent folds.
            if name=="status_decay_difference" and target=="difference":
                vals=[]
                for k in keys:
                    ss=[endpoint_fit([r for r in rows if r["year"]==y and r["block"]!=k],fields,target) for y in year]
                    if all(v is not None for v in ss):vals.append(float(np.mean([c@v[0] for v in ss])))
                z[name]["delete_block"]={"estimable":len(vals),"positive":sum(v>0 for v in vals),
                    "range":[min(vals),max(vals)] if vals else None}
        out[target]=z
    return out

def run(frame,axial,out):
    f=load(frame,FRAME_SHA,"frozen_hwi_537_frame.json")
    g=load(axial,AXIAL_SHA,"rail_axial_orientation.json")
    orig=load(axial,AXIAL_SHA,"hwi_rail_axial_models.json")
    assert g["frame_sha256"]==FRAME_SHA and g["cells"]==498 and g["maximum_km_replay_error"]<.010001
    lookup={tuple(r["cell"]):r["status"] for r in g["rows"]}
    env={};audit={}
    for k in ENV:env[k],audit[k]=candidates(f["years"][YEARS[0]],k)
    # Verify reconstructed adjacent gaps for every original boundary.
    for r in f["years"][YEARS[0]]:
        a,b=key(r)
        for k in ENV:assert abs(exact_gap(a,b,env[k])-r["diff_"+k])<1e-8
    rows=augment(bbs_rows(lookup),lookup,env)
    assert len(rows)==699*3
    sub=[r for r in rows if r["env_complete"]]
    assert all(r["avail_active_normal"]==1 for r in rows)
    base=DIST+ALIGN+DA
    mod=MOD if len({r["avail_inactive_normal"] for r in rows})>1 else tuple(k for k in MOD if k!="dist_avail_inactive_normal")
    models={"original":(rows,base),"coherence_and_quantity":(rows,base+mod),
            "quadrature":(rows,base+mod+QUAD+DQ)}
    if len(sub)>=300*3 and len({r["block"] for r in sub})>=10:
        models.update(environment_common_baseline=(sub,base+mod),
                      environment_adjusted=(sub,base+mod+ENV_DIFF+ENV_MOD),
                      environment_and_quadrature=(sub,base+mod+ENV_DIFF+ENV_MOD+QUAD+DQ))
    ans={"method":"Same 156 BBS cells, 699 pairs within 600km; original exact endpoint FE replay. Add distance interactions with mapped rail amount/coherence/availability, then exact pair environmental gaps and gap-by-distance on a fixed common subset; 45-degree quadrature sensitivity. Reconstruct endpoint context from original means/gaps, retain only uniquely determined pair gaps. Annual cluster-score interval plus small-block t and deletion diagnostic; no causal or movement inference. Posthoc.",
        "environment_reconstruction":audit,"distance_nuisance_terms":list(mod),"all_pairs":699,"environment_complete_pairs":len(sub)//3,
        "environment_complete_blocks":len({r["block"] for r in sub}),"results":{}}
    for name,(rr,fields) in models.items():
        ans["results"][name]={"pairs":len(rr)//3,"blocks":len({r["block"] for r in rr}),
            "effects":estimate(rr,fields,("difference","low","high"))}
    old=orig["bbs"]["effects"]["rail_orientation"]["difference"]["decay_interaction_status_difference"]
    assert abs(ans["results"]["original"]["effects"]["difference"]["status_decay_difference"]["estimate"]-old["estimate"])<1e-10
    out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(ans,indent=2,allow_nan=False))
    slim={k:v for k,v in ans.items() if k!="results"}
    slim["results"]={k:{"pairs":v["pairs"],"blocks":v["blocks"],"difference":v["effects"]["difference"]} for k,v in ans["results"].items()}
    print("AXIAL_ROBUST "+json.dumps(slim,allow_nan=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("frame","axial","out"):p.add_argument("--"+k,type=Path,required=True)
    with threadpool_limits(limits=1):run(**vars(p.parse_args()))
