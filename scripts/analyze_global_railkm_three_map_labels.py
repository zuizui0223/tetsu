#!/usr/bin/env python3
"""Retrospective fixed global sample map-label contrast. No new sites/raster reads."""
import argparse, collections, hashlib, json, math, random, statistics, zipfile
from pathlib import Path
import numpy as np
from pyproj import Geod, Transformer
import analyze_global_unconditional_railkm_habitat as base
import analyze_global_railkm_context_decomposition as audit
import analyze_global_railkm_local_background as bg
from aggregate_world_rail_by_status_railstatus import category,CATEGORIES
from build_global_Overture_physical_connector_components_v361 import validate_files
from sample_entire_global_GERS_railkm_WGS84_v368b import stream_source_rails,seg_m,true_WGS84_geodesic_at,original_rail_flags_at_fraction

BG_SHA="be956af3c98be9b527c1af3001fbd17d99896c1595b081ad18c3986f775673e6"
GROUPS=("active_candidate","disused","abandoned")
PAIRS=(("active_candidate","disused"),("disused","abandoned"),("active_candidate","abandoned"))
MIN_N=100;MIN_BLOCKS=20;NBOOT=1999
def label(c,flags):
    f=flags&{"is_abandoned","is_disused","is_under_construction"}
    if c=="active_normal" and not f:return "active_candidate"
    if c=="inactive_normal" and f=={"is_disused"}:return "disused"
    if c=="inactive_normal" and f=={"is_abandoned"}:return "abandoned"
    return "other_or_mixed"

def read_bg(path):
    if hashlib.sha256(path.read_bytes()).hexdigest()!=BG_SHA:raise ValueError("Control ZIP digest changed")
    with zipfile.ZipFile(path) as z:
        names=[n for n in z.namelist() if n.rsplit("/",1)[-1]=="global_railkm_local_background.json"]
        if len(names)!=1:raise ValueError("Unexpected control ZIP")
        return json.loads(z.read(names[0]))
def close(a,b):
    if abs(a-b)>1e-10:raise ValueError("Original contrast replay mismatch")
def key(r):return (r["status_class"],r["draw"])
def replay_bg(d,previous):
    if d["version"]!="global-railkm-local-background-v1" or not d["original_sample_replayed"] or d["source_sample_sha256"]!=audit.SHA:raise ValueError("Wrong control artifact")
    orig={key(r):r for r in previous["rows"] if r.get("measurement") is not None}
    rows=d["rows"];lookup={key(r):r for r in rows}
    if len(rows)!=985 or len(lookup)!=985 or set(orig)!=set(lookup):raise ValueError("Measured draw set changed")
    for k,r in lookup.items():
        if orig[k]["measurement"]!=r["measurement"] or orig[k]["block1000"]!=r["block1000"]:raise ValueError("Old measurement or block mismatch")
        if r.get("controls") is not None and (len(r["controls"])!=2 or r["control_status"]!="complete"):raise ValueError("Control gate changed")
    groups={c:[r for r in rows if r["status_class"]==c and r.get("controls") is not None] for c in base.CATS}
    if [len(groups[c]) for c in base.CATS]!=[403,435]:raise ValueError("Complete-control count mismatch")
    # Original code reproduces the existing primary and all secondary contrast entries.
    for metric in bg.METRICS:
        got=bg.compare(groups,metric)
        want=d["metrics"][metric]
        if got["status"]!=want["status"] or got["n"]!=want["n"] or got["blocks"]!=want["blocks"]:raise ValueError("Original outcome support mismatch")
        for p,v in got["contrasts"].items():
            w=want["contrasts"][p]
            close(v["difference"],w["difference"])
            for k in ("means","interval95_spatial_approx"):
                for a,b in zip(v[k],w[k]):close(a,b)
    shared=bg.shared(groups);want=d["shared_block"]
    if shared["blocks"]!=66 or shared["overlap_draw_equivalents"]!=228:raise ValueError("Original shared support changed")
    for m,z in shared["contrasts"].items():
        for k,v in z.items():
            w=want["contrasts"][m][k];close(v["difference"],w["difference"])
            for a,b in zip(v["interval95_block_bootstrap"],w["interval95_block_bootstrap"]):close(a,b)
    return lookup

def replay_draws(paths,previous):
    # Exact original random target streams, full world source, and point-scope status.
    lookup={key(r):r for r in previous["rows"]}
    orig=previous["length_census"]
    length={c:orig["total_km"][c]*1000 for c in CATEGORIES}
    g=Geod(ellps="WGS84");eq=Transformer.from_crs(4326,6933,always_xy=True)
    targets={}
    for c in base.CATS:
        rng=random.Random(hashlib.sha256((base.SEED+"|"+c).encode()).hexdigest())
        targets[c]=sorted((rng.random()*length[c],i) for i in range(base.N))
    current=collections.Counter();acc=collections.Counter();cnt=collections.Counter();out={}
    for r in stream_source_rails(paths):
        cnt["rows"]+=1;c=category(r)
        if c not in CATEGORIES:continue
        cnt[c]+=1;shape,L=seg_m(r,g);lo=acc[c];hi=lo+L
        if c in base.CATS:
            while current[c]<base.N and targets[c][current[c]][0]<hi:
                t,i=targets[c][current[c]]
                if L<=0 or t<lo:raise ValueError("Draw cumulative length mismatch")
                f=(t-lo)/L;xy=true_WGS84_geodesic_at(shape,f,g);flags=original_rail_flags_at_fraction(r.get("rail_flags"),f)
                point=base.point_state(c,flags);x,y=eq.transform(*xy)
                block=[math.floor(x/base.BLOCK),math.floor(y/base.BLOCK)] if math.isfinite(x) and math.isfinite(y) else None
                q=lookup[c,i]
                geo=base.coordinates(shape,xy)[1] if point=="surface_candidate" else "not_surface_candidate"
                if (block!=q["block1000"] or point!=q["point_state"] or geo!=q["geometry_status"] or base.whole_surface(r,c)!=q["whole_surface"]):
                    raise ValueError("Original draw geometry replay failed")
                out[c,i]=label(c,flags);current[c]+=1
        acc[c]=hi
    if cnt["rows"]!=2054855 or any(cnt[c]!=orig["counts"][c] or abs(acc[c]-length[c])>.05 for c in CATEGORIES):
        raise ValueError("Original global counts/length replay failed")
    if any(current[c]!=base.N for c in base.CATS) or set(out)!=set(lookup):raise ValueError("Incomplete draw replay")
    return out,{"global_counts":dict(cnt),"lengths_km":{c:acc[c]/1000 for c in CATEGORIES},"exact_draw_ids_replayed":len(out)}

def support(groups):
    by={g:collections.defaultdict(list) for g in GROUPS}
    for g,rr in groups.items():
        for r in rr:by[g][tuple(r["block1000"])].append(r)
    ans={};mat={}
    for a,b in PAIRS:
        common=sorted(set(by[a])&set(by[b]))
        w={k:min(len(by[a][k]),len(by[b][k])) for k in common}
        n=sum(w.values());G=len(common)
        name=a+"_minus_"+b
        ok=min(len(groups[a]),len(groups[b]))>=MIN_N and min(len(by[a]),len(by[b]))>=MIN_BLOCKS and n>=MIN_N and G>=MIN_BLOCKS
        ans[name]={"n":[len(groups[a]),len(groups[b])],"blocks":[len(by[a]),len(by[b])],"common_blocks":G,"overlap_draw_equivalents":n,"status":"estimated" if ok else "insufficient_support"}
        if ok:mat[name]=(a,b,w)
    return by,ans,mat

def fit(groups,by,mat):
    # Same joint resampling of the union of common blocks for all supported pairwise contrasts.
    if not mat:return {},None
    keys=sorted(set().union(*(set(w) for a,b,w in mat.values())))
    rng=np.random.default_rng(20261201);draw=rng.integers(0,len(keys),size=(NBOOT,len(keys)))
    result={};boot={}
    for name,(a,b,w) in mat.items():
        W=np.array([w.get(k,0) for k in keys],float)
        ds=np.zeros((len(keys),3))
        for i,k in enumerate(keys):
            if W[i]:ds[i]=np.mean([bg.vals(r,"built_center") for r in by[a][k]],axis=0)-np.mean([bg.vals(r,"built_center") for r in by[b][k]],axis=0)
        mu=W@ds/W.sum();den=W[draw].sum(axis=1)
        sim=np.full((NBOOT,3),np.nan);valid=den>0
        sim[valid]=(W[draw[valid],None]*ds[draw[valid]]).sum(axis=1)/den[valid,None]
        if sum(valid)<.9*NBOOT:raise ValueError("Too few valid fixed block bootstrap draws")
        out={}
        for i,k in enumerate(("rail","control","excess")):
            aa=np.array([bg.vals(r,"built_center")[i] for r in groups[a]])
            bb=np.array([bg.vals(r,"built_center")[i] for r in groups[b]])
            out[k]={"unadjusted_group_means":[float(aa.mean()),float(bb.mean())],"unadjusted_difference":float(aa.mean()-bb.mean()),
                    "common_block_difference":float(mu[i]),"interval95_block_bootstrap":np.quantile(sim[valid,i],[.025,.975]).tolist()}
        close(mu[0]-mu[1],mu[2])
        # Family includes all three prespecified comparisons even if some are unsupported.
        out["excess"]["interval_family95_bonferroni_bootstrap"]=np.quantile(sim[valid,2],[.05/6,1-.05/6]).tolist()
        result[name]=out;boot[name]=sim[:,2]
    names=list(boot)
    arr=np.column_stack([boot[n] for n in names]);valid=np.all(np.isfinite(arr),axis=1)
    if sum(valid)<.9*NBOOT:raise ValueError("Too few joint replicates")
    cov=np.atleast_2d(np.cov(arr[valid],rowvar=False,ddof=1))
    return result,{"comparison_order":names,"valid_bootstrap_draws":int(sum(valid)),"common_block_excess_covariance":cov.tolist(),
                   "note":"Pair-specific overlap weights; contrasts need not telescope. Familywise intervals are approximate."}

def selftest():
    assert label("inactive_normal",{"is_disused"})=="disused"
    assert label("inactive_normal",{"is_disused","is_abandoned"})=="other_or_mixed"
    assert label("inactive_normal",set())=="other_or_mixed"
    x={g:[{"block1000":[i%20,0]} for i in range(100)] for g in GROUPS}
    _,s,m=support(x);assert len(m)==3 and all(v["overlap_draw_equivalents"]==100 for v in s.values())
    x["abandoned"]=x["abandoned"][:99];_,s,m=support(x);assert len(m)==1

def main():
    p=argparse.ArgumentParser()
    for k in ("rail-dir","census","sample","background","out"):p.add_argument("--"+k,type=Path)
    p.add_argument("--self-test",action="store_true");a=p.parse_args();selftest()
    if a.self_test:return
    previous=audit.load(a.sample);audit.validate(previous)
    control=read_bg(a.background)
    paths=validate_files(a.rail_dir,json.loads(a.census.read_text()))
    labels,qa=replay_draws(paths,previous)
    # Check geometry and support before computing any new subgroup effects.
    orig={key(r):r for r in previous["rows"]};rows=control["rows"]
    if len(rows)!=985 or len({key(r) for r in rows})!=985:raise ValueError("Unexpected control frame")
    counts={}
    for g in (*GROUPS,"other_or_mixed"):
        kk=[k for k,v in labels.items() if v==g];complete=[r for r in rows if labels[key(r)]==g and r.get("controls") is not None]
        counts[g]={"all_draws":len(kk),"surface_measured":sum(orig[k].get("measurement") is not None for k in kk),
                   "complete_control_draws":len(complete),"complete_control_blocks":len({tuple(r["block1000"]) for r in complete})}
    groups={g:[r for r in rows if labels[key(r)]==g and r.get("controls") is not None] for g in GROUPS}
    by,ss,mat=support(groups)
    print(json.dumps({"outcome_blind_subgroup_support":counts,"pair_support":ss}),flush=True)
    replay_bg(control,previous)
    results,cov=fit(groups,by,mat)
    out={"version":"global-railkm-three-map-labels-v1","source_sample_sha256":audit.SHA,"source_background_sha256":BG_SHA,
         "source_replay":qa,"original_effects_replayed":True,"counts":counts,"pair_support":ss,"primary_built_center":results,"joint_covariance":cov,
         "limits":["Retrospective subgroup split of fixed mapped segment-length sample, not an independent experiment.",
                   "Only point-scoped exclusive tags; unmapped historical corridors absent by design, conflicting tags not reassigned.",
                   "WorldCover 2021 versus 2026 map; track removal, operation cessation, management, restoration dates not verified.",
                   "Control offsets may contain roads; complete-control selection and overlapping geography alter estimands.",
                   "France calibration shows disused enrichment but poor abandoned identification; no physical-state or causal recovery inference.",
                   "Existing >=100 draw equivalents and >=20 blocks gate, no threshold relaxation, no biological or additional landcover outcomes."]}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,allow_nan=False,indent=2));print(json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
