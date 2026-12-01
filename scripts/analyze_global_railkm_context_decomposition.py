#!/usr/bin/env python3
"""Replay and decompose the fixed global rail-km probability sample."""
import argparse,collections,hashlib,json,math,random,statistics,zipfile
from pathlib import Path
SHA="8499d32d2e29482c2b233d8f609af103034ee82b1e71198089e16f46d8b88e1e"
CATS=("active_normal","inactive_normal")
DEFS=("all_open","natural_open")
N=512
BOOT=1999
SEED="global-railkm-context-20261201-v1"
def load(p):
    if hashlib.sha256(p.read_bytes()).hexdigest()!=SHA:raise ValueError("Source ZIP digest mismatch")
    with zipfile.ZipFile(p) as z:
        n=[s for s in z.namelist() if s.rsplit("/",1)[-1]=="global_unconditional_railkm_habitat.json"]
        if len(n)!=1:raise ValueError("Unexpected archive members")
        return json.loads(z.read(n[0]))
def context(r):
    q=r["measurement"]["all_open"]
    a,b=q["forest_available"],q["both_forested"]
    if (a,b) not in ((0.,0.),(1.,0.),(1.,1.)):raise ValueError("Invalid forest geometry")
    return int(a+b)
def vals(r):
    a,b=(r["measurement"][d] for d in DEFS)
    e=a["any_edge"];n=b["any_edge"]
    assert e>=n and e<=a["forest_available"]
    return dict(all_edge=e,natural_edge=n,dependent_edge=e-n,built_center=a["built_center"],
                tree_center=a["center_tree_majority"],forest_available=a["forest_available"])
def close(a,b):
    if abs(a-b)>1e-10:raise ValueError(f"Replay mismatch {a} != {b}")
def scores(groups):
    s=collections.Counter()
    for sign,rows,fn in groups:
        mu=statistics.mean(fn(r) for r in rows)
        for r in rows:s[tuple(r["block1000"])]+=sign*(fn(r)-mu)/len(rows)
    G=len(s);return 1.96*math.sqrt(G/(G-1)*sum(v*v for v in s.values())),G
def validate(d):
    assert d["version"]=="global-unconditional-railkm-habitat-v1"
    assert len(d["rows"])==2*N
    rows={}
    for c,wanted in zip(CATS,(479,506)):
        allr=[r for r in d["rows"] if r["status_class"]==c]
        assert len(allr)==N and {r["draw"] for r in allr}==set(range(N))
        rr=[r for r in allr if r.get("measurement") is not None]
        assert len(rr)==wanted and all(r["point_state"]=="surface_candidate" for r in rr)
        assert sum(r["point_state"]=="surface_candidate" for r in allr)==wanted
        rows[c]=rr
        for definition,mm in d["summary"]["by_status"][c]["metrics"].items():
            for k,v in mm.items():
                f=lambda r:r["measurement"][definition][k]
                m=statistics.mean(f(r) for r in rr);h,G=scores([(1,rr,f)])
                close(m,v["estimate"]);assert G==v["blocks"]
                for x,y in zip((max(0,m-h),min(1,m+h)),v["interval95_spatial_approx"]):close(x,y)
                for x in v["surface_sample_missing_bounds"]:close(x,m)
                for x in v["joint_screen_eligible_and_metric_bounds_all_draws"]:close(x,m*len(rr)/N)
    for definition,mm in d["summary"]["active_minus_inactive"].items():
        for k,v in mm.items():
            f=lambda r:r["measurement"][definition][k]
            a,b=(rows[c] for c in CATS)
            m=statistics.mean(map(f,a))-statistics.mean(map(f,b));h,G=scores([(1,a,f),(-1,b,f)])
            close(m,v["estimate"]);assert G==v["blocks"]
            for x,y in zip((m-h,m+h),v["interval95_spatial_approx"]):close(x,y)
    return rows
METRICS=("all_edge","natural_edge","dependent_edge","built_center","tree_center")
EDGE=METRICS[:3]
def components(groups,metric):
    pp=[];qq=[];cnt=[]
    for c in CATS:
        rr=groups[c];n=len(rr)
        strata=[[r for r in rr if context(r)==k] for k in range(3)]
        nn=[len(x) for x in strata]
        if not all(nn):return None
        pp.append([v/n for v in nn]);qq.append([statistics.mean(vals(r)[metric] for r in x) for x in strata]);cnt.append(nn)
    p,q=pp;u,v=qq
    total=sum(p[i]*u[i]-q[i]*v[i] for i in range(3))
    mix=sum((p[i]-q[i])*(u[i]+v[i])/2 for i in range(3))
    within=sum((p[i]+q[i])*(u[i]-v[i])/2 for i in range(3))
    close(total,mix+within)
    return {"total":total,"context_mix":mix,"within_context":within,"context_counts":cnt,"context_rates":qq}
def overlap(groups,with_context):
    strata={c:collections.defaultdict(list) for c in CATS}
    for c,rr in groups.items():
        for r in rr:
            k=tuple(r["block1000"]);k=(k,context(r)) if with_context else (k,)
            strata[c][k].append(r)
    a,b=(strata[c] for c in CATS)
    keys=sorted(set(a)&set(b));w={k:min(len(a[k]),len(b[k])) for k in keys}
    n=sum(w.values());G=len({k[0] for k in keys})
    out={"overlap_draw_equivalents":n,"blocks":G,"strata":len(keys),
         "retained_raw_draws":[sum(len(s[k]) for k in keys) for s in (a,b)]}
    if n<100 or G<20:return dict(out,status="insufficient_support")
    out["status"]="estimated"
    out["effects"]={m:sum(w[k]*(statistics.mean(vals(r)[m] for r in a[k])-statistics.mean(vals(r)[m] for r in b[k])) for k in keys)/n for m in METRICS}
    return out
def point(groups):
    raw={m:statistics.mean(vals(r)[m] for r in groups[CATS[0]])-statistics.mean(vals(r)[m] for r in groups[CATS[1]]) for m in METRICS}
    return {"raw":raw,"decomposition":{m:components(groups,m) for m in EDGE},
            "block_overlap":overlap(groups,False),"block_context_overlap":overlap(groups,True)}
def qtile(x,p):
    x=sorted(x);j=(len(x)-1)*p;i=int(j);return x[i]+(j-i)*(x[min(i+1,len(x)-1)]-x[i])
def bootstrap(groups):
    by=collections.defaultdict(lambda:{c:[] for c in CATS})
    for c,rs in groups.items():
        for r in rs:by[tuple(r["block1000"])][c].append(r)
    keys=sorted(by);rng=random.Random(SEED)
    rec=collections.defaultdict(list)
    for _ in range(BOOT):
        rr={c:[] for c in CATS}
        for k in rng.choices(keys,k=len(keys)):
            for c in CATS:rr[c].extend(by[k][c])
        if not all(rr.values()):continue
        z=point(rr)
        for m,v in z["raw"].items():rec["raw/"+m].append(v)
        for m,v in z["decomposition"].items():
            if v is not None:
                for k in ("total","context_mix","within_context"):rec["decomp/"+m+"/"+k].append(v[k])
        # Overlap estimator resamples blocks; repeated copies correctly repeat
        # their min-count weight. Use bootstrap support only for diagnostics.
        for label in ("block_overlap","block_context_overlap"):
            v=z[label]
            if v["status"]=="estimated":
                for m,x in v["effects"].items():rec[label+"/"+m].append(x)
    return {k:{"valid_draws":len(v),"percentile95":[qtile(v,.025),qtile(v,.975)]} for k,v in rec.items() if len(v)>=.9*BOOT}
def main():
    p=argparse.ArgumentParser();p.add_argument("--source",type=Path,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    d=load(a.source);groups=validate(d)
    ans={"version":"global-railkm-context-decomposition-v1","source_sha256":SHA,"prior_replayed":True,
         "point":point(groups),"bootstrap":bootstrap(groups),
         "limits":["Same sample, retrospective arithmetic decomposition; no causal mediation",
                   "Overlap-weighted common geography is a different estimand; not matched sites",
                   "Dependent edge requires inclusion of crop/built classes, not proof of artificial surface alone",
                   "Bootstrap spatial intervals approximate and not adjusted for multiplicity; no recovery or species use"]}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(ans,allow_nan=False,indent=2))
    print(json.dumps(ans,allow_nan=False),flush=True)
if __name__=="__main__":main()
