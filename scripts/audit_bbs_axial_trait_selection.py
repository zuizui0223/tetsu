"""Audit sensitivity of the BBS axial interaction to trait-support selection.

No new trait hypothesis. Separate geographic support restriction from taxon
restriction; fixed-denominator species contributions sum to the effect.
Random pair removal is descriptive and conditional on observed block counts,
not a missing-at-random assumption or significance test.
"""
import argparse,json,math
from collections import defaultdict,Counter
from pathlib import Path
import numpy as np
from threadpoolctl import threadpool_limits
from analyze_hwi_centre_state_annual_bridge import load,FRAME_SHA,YEARS,CATS,summ
from analyze_hwi_rail_axial_orientation import bbs_rows,endpoint_fit,DIST,ALIGN
from analyze_bbs_axial_decay_robustness import AXIAL_SHA,ENV,DA,MOD,ENV_DIFF,ENV_MOD,candidates,augment
from analyze_bbs_axial_trait_strata import masks,make_rows,common

FIELDS=DIST+ALIGN+DA+tuple(k for k in MOD if k!="dist_avail_inactive_normal")+ENV_DIFF+ENV_MOD
CONTRAST=np.array([math.log(2)*(1 if k==DA[0] else -1 if k==DA[1] else 0) for k in FIELDS])
def pair(r):return (r["a"],r["b"])

def design(rows):
    # Fixed endpoint projections for the full selected graph; use exact
    # analytic linear functional of the outcome, including each block weight.
    groups=defaultdict(list)
    for i,r in enumerate(rows):groups[r["block"]].append(i)
    X=np.array([[r[k] for k in FIELDS] for r in rows])
    A=np.zeros_like(X);w=np.zeros(len(rows))
    for k,ii in groups.items():
        nodes=sorted({v for i in ii for v in pair(rows[i])})
        mp={v:i for i,v in enumerate(nodes)}
        D=np.zeros((len(ii),len(nodes)))
        for j,i in enumerate(ii):
            for v in pair(rows[i]):D[j,mp[v]]=1
        z=X[ii]-D@np.linalg.lstsq(D,X[ii],rcond=1e-10)[0]
        w[ii]=1/len(ii)
        A[ii]=z*np.sqrt(w[ii,None])
    norm=np.linalg.norm(A,axis=0)
    if min(norm)<1e-9:return None
    Z=A/norm
    if np.linalg.matrix_rank(Z,tol=1e-8)<len(FIELDS):return None
    inv=np.linalg.inv(Z.T@Z)
    u=inv@(CONTRAST/norm)
    W=np.sqrt(w)*(Z@u)
    assert np.allclose(W@X,CONTRAST,atol=1e-8,rtol=0)
    assert abs(W.sum())<1e-8
    return W

def split_effect(rows,target):
    vals=[];scores=[];keys=None
    for y in YEARS:
        rr=[r for r in rows if r["year"]==int(y)]
        fit=endpoint_fit(rr,FIELDS,target)
        assert fit is not None
        v=CONTRAST@fit[0];s=fit[1]@CONTRAST
        if keys is None:keys=fit[2]
        assert keys==fit[2]
        vals.append(v);scores.append(s)
    return summ(np.array(vals),np.stack(scores),keys)

def contributions(rows,det,mask=None):
    ans=defaultdict(float);pool=defaultdict(set)
    for y in YEARS:
        rr=sorted((r for r in rows if r["year"]==int(y)),key=pair)
        W=design(rr);assert W is not None
        total=0.
        for r,w in zip(rr,W):
            for g,sign in (("low",1),("high",-1)):
                a,b=(det[r[k],r["year"]][g] for k in ("a","b"))
                spp=(a.keys()|b.keys())
                if mask is not None:spp=spp&mask
                sh={s:a.get(s,0.)*b.get(s,0.) for s in spp}
                un=sum(a.get(s,0.)+b.get(s,0.)-p for s,p in sh.items())
                assert un>0
                for s,p in sh.items():
                    ans[s]+=w*sign*p/un/3
                    pool[s].add(g)
                total+=w*sign*sum(sh.values())/un
        target="all" if mask is None else "territory_matched"
        v=endpoint_fit(rr,FIELDS,target)
        assert abs(total-CONTRAST@v[0])<1e-10
    assert all(len(g)==1 for g in pool.values())
    return dict(ans)

def run(frame,axial,avonet,territory,out):
    f=load(frame,FRAME_SHA,"frozen_hwi_537_frame.json")
    g=load(axial,AXIAL_SHA,"rail_axial_orientation.json")
    assert g["cells"]==498 and g["frame_sha256"]==FRAME_SHA
    lookup={tuple(r["cell"]):r["status"] for r in g["rows"]}
    env={k:candidates(f["years"][YEARS[0]],k)[0] for k in ENV}
    rows=augment(bbs_rows(lookup),lookup,env)
    assert len(rows)==699*3 and all(r["env_complete"] for r in rows)
    masks_,audit,det=masks(avonet,territory)
    rows=make_rows(rows,masks_,det)
    sub=common(rows,["territory_matched"])
    assert len(sub)==666*3
    a=split_effect(rows,"all");b=split_effect(sub,"all");c=split_effect(sub,"territory_matched")
    assert abs(a["estimate"]-.07199465157749563)<1e-10
    assert abs(b["estimate"]+.035769683124929376)<1e-10
    assert abs(c["estimate"]+.023143708794856915)<1e-10
    for r in sub:r["taxon_change"]=r["territory_matched"]-r["all"]
    delta=split_effect(sub,"taxon_change")
    assert abs(delta["estimate"]-(c["estimate"]-b["estimate"]))<1e-10
    p0=contributions(rows,det);p1=contributions(sub,det);p2=contributions(sub,det,masks_["territory_matched"])
    assert abs(sum(p0.values())-a["estimate"])<1e-10
    assert abs(sum(p1.values())-b["estimate"])<1e-10
    assert abs(sum(p2.values())-c["estimate"])<1e-10
    effects=[{"species":s,"all_699":p0.get(s,0.),"all_666":p1.get(s,0.),
      "matched_666":p2.get(s,0.),"geographic_change":p1.get(s,0.)-p0.get(s,0.),
      "taxon_change":p2.get(s,0.)-p1.get(s,0.)} for s in sorted(p0.keys()|p1.keys()|p2.keys())]
    effects.sort(key=lambda r:abs(r["geographic_change"]),reverse=True)
    # Reference experiment: same number of omitted pairs per block, and
    # sensitivity matching counts within fixed distance thirds per block.
    # Preserve year-common outcomes and refit endpoint FE after deletion.
    one=sorted((r for r in rows if r["year"]==2023),key=pair)
    assert len(one)==699
    retained={pair(r) for r in sub if r["year"]==2023}
    removed=np.array([pair(r) not in retained for r in one])
    assert removed.sum()==33
    ym=defaultdict(list)
    for r in rows:ym[pair(r)].append(r["all"])
    assert all(len(v)==3 for v in ym.values())
    yy=np.array([np.mean(ym[pair(r)]) for r in one])
    W=design(one);assert W is not None and abs(W@yy-a["estimate"])<1e-10
    # Fixed-design block scores are not exact refits; calculate both pair
    # influence and full reweighting explicitly.
    kept=np.flatnonzero(~removed)
    W1=design([one[i] for i in kept]);assert W1 is not None
    assert abs(W1@yy[kept]-b["estimate"])<1e-10
    influence=-float(W[removed]@yy[removed])
    reweight=float((W1-W[kept])@yy[kept])
    assert abs(influence+reweight-(b["estimate"]-a["estimate"]))<1e-10
    # Geographic support summaries, no precise coordinates exported.
    d0=Counter(v for r in one for v in pair(r))
    d1=Counter(v for i in kept for v in pair(one[i]))
    counts=Counter(r["block"] for i,r in enumerate(one) if removed[i])
    q=np.quantile([r["km"] for r in one],[1/3,2/3])
    strata={}
    for strat in ("block","block_distance"):
        by=defaultdict(list)
        for i,r in enumerate(one):
            z=r["block"] if strat=="block" else (r["block"],int(np.searchsorted(q,r["km"])))
            by[z].append(i)
        rng=np.random.default_rng(20261204)
        sims=[]
        for _ in range(999):
            drop=np.zeros(len(one),dtype=bool)
            for ii in by.values():
                n=int(removed[ii].sum())
                if n:drop[rng.choice(ii,n,replace=False)]=True
            ix=np.flatnonzero(~drop)
            w=design([one[i] for i in ix])
            if w is not None:sims.append(float(w@yy[ix]))
        z=np.array(sims)
        strata[strat]={"estimable":len(z),"central95":np.quantile(z,[.025,.5,.975]).tolist(),
          "negative":int((z<0).sum()),"at_or_below_actual_restricted":int((z<=b["estimate"]).sum())}
    ans={"method":"Posthoc selection audit, same fixed BBS 699 pairs and verified environment-adjusted endpoint FE. Separate 33-pair exclusion from restricting to territoriality-matched species. Species contributions fixed-denominator linear accounting (not leave-species-out). Refits after 999 random removals preserving number removed per block, then block by fixed distance thirds; descriptive comparison, not a formal missingness null. No new movement or causal claim.",
        "all_699":a,"all_666":b,"matched_666":c,"paired_taxon_change":delta,
        "geographic_selection_change":b["estimate"]-a["estimate"],
        "removed_pair_fixed_weight_contribution":influence,
        "retained_pair_reweighting_contribution":reweight,
        "selection_support":{"removed":int(removed.sum()),"affected_blocks":len(counts),
            "blocks_removed_counts":sorted(counts.values(),reverse=True),
            "cells_without_remaining_pairs":len(set(d0)-set(d1)),
            "cells_with_reduced_degree":sum(d1[v]<d0[v] for v in d0),
            "removed_km_quantiles":np.quantile([r["km"] for i,r in enumerate(one) if removed[i]],[0,.25,.5,.75,1]).tolist(),
            "retained_km_quantiles":np.quantile([one[i]["km"] for i in kept],[0,.25,.5,.75,1]).tolist(),
            "removed_abs_linear_weight_fraction":float(np.abs(W[removed]).sum()/np.abs(W).sum())},
        "random_deletion":strata,"species_contributions":effects}
    out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(ans,indent=2,allow_nan=False))
    slim={k:v for k,v in ans.items() if k!="species_contributions"}
    slim["top_geographic_change_contributions"]=effects[:10]
    print("AXIAL_SELECTION "+json.dumps(slim,allow_nan=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("frame","axial","avonet","territory","out"):p.add_argument("--"+k,type=Path,required=True)
    with threadpool_limits(limits=1):run(**vars(p.parse_args()))
