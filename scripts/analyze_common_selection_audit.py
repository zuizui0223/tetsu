#!/usr/bin/env python3
"""Retrospective audit of 369 -> 227 selection; same frozen observations and design."""
import argparse, json, math
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
import analyze_common_functional_panel as c

Y=c.YEARS
T=c.TERMS
ROAD=c.road
SEED=20261201
DRAWS=399

def group(r):return (r["continent"],r["block"])
def groups(rows):
    g=defaultdict(list)
    for k,r in rows.items():g[group(r)].append(k)
    return g
def local(rows,keys):
    return {r["key"] for r in ROAD.b.local_support([rows[k] for k in sorted(keys)])}
def audit_fit(rows,keys):
    keys=local(rows[Y[0]],keys)
    by={y:[rows[y][k] for k in sorted(keys)] for y in Y}
    q={"n_cells":len(keys),"n_blocks":len({group(r) for r in by[Y[0]]}),"continents":dict(Counter(r["continent"] for r in by[Y[0]])),"annual":{}}
    if not keys:return dict(q,status="not_estimable"),None
    fs={}
    for y in Y:
        v,fs[y]=c.fit(by[y]);q["annual"][y]=v
        if v["n_cells"]!=len(keys):raise ValueError("support drift")
    if any(fs[y] is None for y in Y):return dict(q,status="not_estimable"),None
    f=c.average(fs)
    return dict(q,status="estimated",earlier_mean={t:ROAD.interval(v) for t,v in f.items()}),f

def compare(expected,actual):
    for t in expected:
        a,b=expected[t],actual[t]
        if abs(a["estimate"]-b["estimate"])>1e-9 or max(abs(x-y) for x,y in zip(a["interval95_approx"],b["interval95_approx"]))>1e-9:
            raise ValueError("previous result replay differs: "+t)

def mixed_score(fs,weights):
    # Finite-cluster correction of each model applied before aligned-block differences.
    # Missing blocks have zero score; these are approximate correlated-fit intervals.
    keys=set().union(*(set(f[1]) for f in fs.values()))
    v=sum(weights[k]*fs[k][0] for k in weights)
    s={j:sum(weights[k]*math.sqrt(len(fs[k][1])/(len(fs[k][1])-1))*fs[k][1].get(j,0.) for k in weights) for j in keys}
    se=math.sqrt(sum(x*x for x in s.values()))
    return {"estimate":v,"interval95_approx":[v-1.96*se,v+1.96*se],"n_union_blocks":len(keys)}

def selection(d,pl,birds,edge,gate):
    order=("source_both_years","bird_plant_quality","edge_known20","edge_observers5","edge_coverage")
    universe=set(tuple(k) for k in d["keys"])
    stages={"all":universe.copy()}
    for name in order:
        def ok(k):
            for y in Y:
                sk=",".join(map(str,k))
                if name=="source_both_years":
                    if k not in edge[y] or k not in pl[y] or sk not in birds[y]:return False
                elif name=="bird_plant_quality":
                    if c.bird_summary(birds[y][sk]) is None or c.trait_summary(pl[y][k]["target_full"],c.AXES["height"],.5) is None:return False
                else:
                    q=edge[y][k]["target_full"]; t=q["traits"]["edge_affinity"]
                    n,den=t["known"],t["denominator"];obs,o,sp=q["counts"]
                    if not 0<=n<=den<=sp<=obs or not 0<=o<=obs:raise ValueError("invalid butterfly counts")
                    if name=="edge_known20" and n<20:return False
                    if name=="edge_observers5" and o<5:return False
                    if name=="edge_coverage" and (not den or n/den<gate):return False
            return True
        stages[name]={k for k in stages[next(reversed(stages))] if ok(k)}
    return stages

def describe(rows,selected,other,edge):
    # All fields are frozen model inputs, not newly measured local habitat.
    def finite(v):return isinstance(v,(int,float)) and math.isfinite(v)
    rr=rows[Y[0]]
    fields=tuple(dict.fromkeys(ROAD.GEO+ROAD.CLIMATE+(ROAD.VECTOR,"agb2024","trait_value","log_observations","log_observers","coverage")))
    def values(keys,f):
        return [rows[y][k][f] for y in Y for k in sorted(keys) if f in rows[y][k] and finite(rows[y][k][f])]
    def med(x):return float(np.median(x)) if x else None
    def stat(a,b):
        if not a or not b:return None
        sd=float(np.std(a+b))
        return {"retained_median":med(a),"excluded_median":med(b),"smd":float((np.mean(a)-np.mean(b))/sd) if sd>1e-12 else None}
    ans={f:stat(values(selected,f),values(other,f)) for f in fields}
    for f in (ROAD.b.ACTIVE,ROAD.b.INACTIVE,ROAD.VECTOR):
        ans[f+"_km"]=stat([math.expm1(v) for v in values(selected,f)],[math.expm1(v) for v in values(other,f)])
    for f in ("known","denominator","coverage","observers","observations"):
        def e(keys):
            out=[]
            for y in Y:
                for k in sorted(keys):
                    if k not in edge[y]:continue
                    q=edge[y][k]["target_full"];t=q["traits"]["edge_affinity"]
                    if f in ("known","denominator"):v=t[f]
                    elif f=="coverage":v=t["known"]/t["denominator"] if t["denominator"] else None
                    else:v=q["counts"][1 if f=="observers" else 0]
                    if finite(v):out.append(v)
            return out
        a,b=e(selected),e(other)
        ans["butterfly_"+f]={"n_retained_cell_years":len(a),"n_excluded_cell_years":len(b),"summary":stat(a,b)}
    return ans

def random_subsets(rows,sel,actual,draws=DRAWS):
    g=groups(rows[Y[0]])
    sg=Counter(group(rows[Y[0]][k]) for k in sel)
    rng=np.random.default_rng(SEED);vals=[];failed=0
    # Preserve EXACT retained block cell counts and all original model/effort inputs.
    for _ in range(draws):
        keys=set()
        for b,n in sorted(sg.items()):
            ks=sorted(g[b])
            keys.update(ks[i] for i in rng.choice(len(ks),n,replace=False))
        q,_=audit_fit(rows,keys)
        if q["status"]!="estimated":failed+=1;continue
        vals.append(q["earlier_mean"]["active_minus_road"]["estimate"])
    if not vals:return {"requested":draws,"estimated":0,"failed":failed}
    a=np.asarray(vals)
    return {"seed":SEED,"requested":draws,"estimated":len(vals),"failed":failed,
            "mean":float(a.mean()),"quantiles_025_25_50_75_975":np.quantile(a,[.025,.25,.5,.75,.975]).tolist(),
            "fraction_positive":float(np.mean(a>0)),"fraction_at_least_selected":float(np.mean(a>=actual)),
            "selected":actual,"values":vals,
            "interpretation":"Descriptive random-subset benchmark conditional on retained block sizes, not exchangeability-based ecological significance or causal selection test."}

def selftest():
    a=(2.,{("x",1):1.,("x",2):2.})
    b=(3.,{("x",1):1.,("x",3):2.})
    assert mixed_score({"a":a,"b":b},{"a":-1.,"b":1.})["estimate"]==1.
    assert abs(mixed_score({"a":a,"b":a},{"a":-1.,"b":1.})["interval95_approx"][1])<1e-12

def main():
    p=argparse.ArgumentParser()
    for k in ("design","birds","bird-result","plants","butterflies","previous","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();selftest();d,b,br,pl,bu,prev=map(c.read,(a.design,a.birds,a.bird_result,a.plants,a.butterflies,a.previous))
    if prev["version"]!="tetsu-common-functional-panel-v1":raise ValueError("wrong prior analysis")
    for k in ("design","birds","bird_result","plants","butterflies"):
        if c.digest(getattr(a,k))!=prev["source_sha256"][k]:raise ValueError("source hash drift "+k)
    c.bird.validate_geography(d["years"])
    pm={y:c.index(pl["grids"][y]) for y in Y};em={y:c.index(bu["grids"]["200000"][y]) for y in Y}
    rows={}
    for y in Y:
        rr,s=c.bird.join_year(d["years"][y],b["years"][y])
        if len(rr)!=369:raise ValueError("original bird universe incomplete")
        rows[y]=c.index(rr)
    stages=selection(d,pm,b["years"],em,.25)
    U=stages["all"];S=local(rows[Y[0]],stages["edge_coverage"])
    if len(S)!=227 or len(stages["edge_coverage"])!=230:raise ValueError("primary membership drift")
    strict=local(rows[Y[0]],selection(d,pm,b["years"],em,.5)["edge_coverage"])
    if len(strict)!=192:raise ValueError("strict membership drift")
    blockset={group(rows[Y[0]][k]) for k in S}
    shared={k for k in U if group(rows[Y[0]][k]) in blockset}
    dropped=U-shared
    stagekeys={"all":U,"shared_blocks_all_cells":shared,"within_shared_selection_first":S|dropped,"selected":S,"excluded":U-S,"strict":strict}
    fits={};scores={}
    for k,keys in stagekeys.items():fits[k],scores[k]=audit_fit(rows,keys)
    compare(br["earlier_mean"],fits["all"]["earlier_mean"])
    compare(prev["primary"]["earlier_raw"]["open"],fits["selected"]["earlier_mean"])
    compare(prev["coverage50"]["earlier_raw"]["open"],fits["strict"]["earlier_mean"])
    print(json.dumps({"stage_models":{k:{x:z for x,z in v.items() if x!="annual"} for k,v in fits.items()}}),flush=True)
    stages_out={}
    for k,ks in stages.items():
        q,_=audit_fit(rows,ks);stages_out[k]={"before_local":len(ks),**{x:z for x,z in q.items() if x!="annual"}}
    # Two orders averaged to avoid assigning an order-dependent effect to geography.
    A,B,C,D=("all","shared_blocks_all_cells","within_shared_selection_first","selected")
    decomposition={}
    if all(scores[k] is not None for k in (A,B,C,D)):
        for t in ("active","inactive","road","active_minus_inactive","active_minus_road"):
            fs={k:scores[k][t] for k in (A,B,C,D)}
            weights={"total":{A:-1.,D:1.},"block_component":{A:-.5,B:.5,C:-.5,D:.5},"within_component":{A:-.5,B:-.5,C:.5,D:.5}}
            z={k:mixed_score(fs,w) for k,w in weights.items()}
            if abs(z["total"]["estimate"]-z["block_component"]["estimate"]-z["within_component"]["estimate"])>1e-12:raise ValueError("decomposition identity")
            decomposition[t]=z
    sg=Counter(group(rows[Y[0]][k]) for k in S);eg=Counter(group(rows[Y[0]][k]) for k in U-S)
    both={g for g in sg if sg[g]>=2 and eg[g]>=2}
    a1={k for k in S if group(rows[Y[0]][k]) in both};a2={k for k in U-S if group(rows[Y[0]][k]) in both}
    m1,s1=audit_fit(rows,a1);m2,s2=audit_fit(rows,a2)
    matched={"retained":m1,"excluded":m2,"common_blocks":len(both)}
    if s1 is not None and s2 is not None:
        matched["difference"]={t:mixed_score({"retained":s1[t],"excluded":s2[t]},{"retained":1.,"excluded":-1.}) for t in T}
    geography={"retained":dict(Counter(rows[Y[0]][k]["continent"] for k in S)),
               "excluded":dict(Counter(rows[Y[0]][k]["continent"] for k in U-S)),
               "excluded_in_retained_blocks":len(shared-S),"excluded_in_dropped_blocks":len(dropped),
               "blocks_total":len(groups(rows[Y[0]])),"blocks_retained":len(blockset),"blocks_both_groups_ge2":len(both)}
    des=describe(rows,S,U-S,em)
    print(json.dumps({"gates":stages_out,"geography":geography,"decomposition":decomposition,"matched_blocks":{k:({x:z for x,z in v.items() if x!="annual"} if isinstance(v,dict) else v) for k,v in matched.items()},"selection_covariates":des},allow_nan=False),flush=True)
    random=random_subsets(rows,S,fits["selected"]["earlier_mean"]["active_minus_road"]["estimate"])
    print(json.dumps({"random_subsets":{k:v for k,v in random.items() if k!="values"}},allow_nan=False),flush=True)
    out={"version":"common-selection-audit-v1","source_sha256":{k:c.digest(getattr(a,k)) for k in ("design","birds","bird_result","plants","butterflies","previous")},"geography":geography,"stage_models":fits,"gate_models":stages_out,"decomposition":decomposition,"matched_blocks":matched,"selection_covariates":des,"random_subsets":random,
         "limits":"Retrospective selection diagnostic, same occurrence records and frozen environmental design. Two-order decomposition is arithmetic, not causal mediation. Random subsets do not model detection or selection probability. No independent replication; selected group can differ in effort, geography and exposure. No eBird."}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,allow_nan=False))
if __name__=="__main__":main()
