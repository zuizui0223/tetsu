#!/usr/bin/env python3
"""Retrospective common-cell functional comparison; no new species observations."""
import argparse, hashlib, json, math
from collections import Counter
from pathlib import Path
import numpy as np
import analyze_global_rail_height_actual_road as road
import check_bird_open369 as bird

YEARS=("2023","2024")
AXES={"height":"height_nonwoody","open":"habitat_density","edge":"edge_affinity"}
TERMS=("active","inactive","road","active_minus_inactive","active_minus_road","inactive_minus_road")
GATES={"height":.5,"open":.5,"edge":.25}

def read(p):
    return json.loads(p.read_text())
def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
def index(rows):
    m={tuple(r["key"]):r for r in rows}
    if len(m)!=len(rows):raise ValueError("duplicate source keys")
    return m

def trait_summary(q,axis,gate):
    t=q["traits"][axis]; n,den=t["known"],t["denominator"]
    obs,observers,species=q["counts"]
    if not 0<=n<=den<=species<=obs or not 0<=observers<=obs:
        raise ValueError("invalid trait counts")
    if n<20 or observers<5 or not den or n/den<gate:return None
    v=t["mean"]
    if v is None or not math.isfinite(v):raise ValueError("invalid trait mean")
    return dict(trait_value=v,coverage=n/den,log_observations=math.log1p(obs),log_observers=math.log1p(observers))

def bird_summary(q):
    n,den,obs,observers=(q[k] for k in ("known","total","observations","observers"))
    if not 0<=n<=den<=obs or not 0<=observers<=obs:raise ValueError("invalid bird counts")
    if n<20 or observers<5 or not den or n/den<.5:return None
    v=q["mean"]
    if not 1<=v<=3:raise ValueError("invalid habitat density")
    return dict(trait_value=v,coverage=n/den,log_observations=math.log1p(obs),log_observers=math.log1p(observers))

def baseline(row):
    r=dict(row,key=tuple(row["key"]))
    if isinstance(r["block"],list):r["block"]=tuple(r["block"])
    return r

def fit(rows):
    return road.fit_roads([road.b.flexible(r) for r in rows],road.VECTOR,flex=True,epoch=2024)

def average(fs):
    return {t:road.combine({y:fs[y][t] for y in YEARS},{y:.5 for y in YEARS}) for t in TERMS}

def verify_plant(design,pm):
    fs={}
    for y in YEARS:
        rr=[]
        for d in design["years"][y]:
            d=baseline(d);v=trait_summary(pm[y][d["key"]]["target_full"],AXES["height"],.5)
            if v is None:raise ValueError("height original gate drift")
            rr.append(dict(d,**v))
        q,fs[y]=fit(rr)
        if q["n_cells"]!=369 or fs[y] is None:raise ValueError("height replay unsupported")
    for t in ("active_minus_inactive","active_minus_road"):
        actual=road.interval(average(fs)[t]);old=design["plant_earlier_mean"][t]
        if abs(actual["estimate"]-old["estimate"])>1e-9 or max(abs(a-b) for a,b in zip(actual["interval95_approx"],old["interval95_approx"]))>1e-9:
            raise ValueError("height original effect/interval replay differs")
    return {t:road.interval(v) for t,v in average(fs).items()}

def panel(design,pm,bm,em,edge_gate,omit=None):
    rows={}
    for y in YEARS:
        rows[y]={k:{} for k in AXES}
        for original in design["years"][y]:
            d=baseline(original);key=d["key"]; sk=",".join(map(str,key))
            if omit is not None and d["continent"]==omit:continue
            if key not in pm[y] or sk not in bm[y] or key not in em[y]:continue
            a=trait_summary(pm[y][key]["target_full"],AXES["height"],.5)
            b=bird_summary(bm[y][sk])
            c=trait_summary(em[y][key]["target_full"],AXES["edge"],edge_gate)
            if any(v is None for v in (a,b,c)):continue
            for axis,v in zip(AXES,(a,b,c)):rows[y][axis][key]=dict(d,**v)
    common=set.intersection(*(set(rows[y][axis]) for y in YEARS for axis in AXES))
    # Fixed geography across all responses and years; remove singleton blocks once.
    keys={r["key"] for r in road.b.local_support([rows[YEARS[0]]["height"][k] for k in sorted(common)])}
    rr={y:{axis:[rows[y][axis][k] for k in sorted(keys)] for axis in AXES} for y in YEARS}
    for y in YEARS:
        for k in keys:
            a=rows[y]["height"][k];z=rows[YEARS[0]]["height"][k]
            if (a["continent"],a["block"])!=(z["continent"],z["block"]):raise ValueError("block drift")
    q={"edge_coverage":edge_gate,"omitted_continent":omit,"common_before_local":len(common),"n_cells":len(keys),
       "continents":dict(Counter(r["continent"] for r in rr[YEARS[0]]["height"])),
       "n_blocks":len({(r["continent"],r["block"]) for r in rr[YEARS[0]]["height"]}),
       "annual":{},"status":"not_estimable"}
    if not keys:return q
    fs={axis:{} for axis in AXES}; raw={}; scales={}
    for axis in AXES:
        vals=np.array([r["trait_value"] for y in YEARS for r in rr[y][axis]],float)
        sd=float(vals.std(ddof=0))
        scales[axis]=sd
        if not math.isfinite(sd) or sd<=1e-12:return dict(q,reason="constant outcome")
        raw[axis]={}
        for y in YEARS:
            s,fs[axis][y]=fit(rr[y][axis])
            raw[axis][y]=s
            if s["n_cells"]!=len(keys):raise ValueError("shared model support drift")
    q["annual"]=raw;q["pooled_outcome_sd"]=scales
    if any(fs[axis][y] is None for axis in AXES for y in YEARS):
        return dict(q,reason="fixed minimum support/exposure variation/rank failed")
    pooled={axis:average(fs[axis]) for axis in AXES}
    norm={a:{t:(v[0]/scales[a],{k:s/scales[a] for k,s in v[1].items()}) for t,v in f.items()} for a,f in pooled.items()}
    pairs={}
    for a,b in (("edge","height"),("edge","open"),("height","open")):
        pairs[a+"_minus_"+b]={t:road.interval(road.combine({a:norm[a][t],b:norm[b][t]},{a:1.,b:-1.})) for t in ("active_minus_inactive","active_minus_road","inactive_minus_road")}
    effects={a:{t:road.interval(v) for t,v in f.items()} for a,f in pooled.items()}
    q.update(status="estimated",earlier_raw=effects,earlier_standardized={a:{t:road.interval(v) for t,v in f.items()} for a,f in norm.items()},paired_standardized_differences=pairs)
    q["directional_pattern"]={
        "height_active_minus_road_negative":effects["height"]["active_minus_road"]["interval95_approx"][1]<0,
        "open_active_minus_road_negative":effects["open"]["active_minus_road"]["interval95_approx"][1]<0,
        "edge_active_minus_inactive_positive":effects["edge"]["active_minus_inactive"]["interval95_approx"][0]>0}
    return q

def selftest():
    q={"traits":{"x":{"known":20,"denominator":40,"mean":.4}},"counts":[90,8,45]}
    assert trait_summary(q,"x",.5)["coverage"]==.5
    assert trait_summary(q,"x",.8) is None
    assert bird_summary({"known":20,"total":40,"observations":90,"observers":8,"mean":2.})["trait_value"]==2.
    z=road.combine({"a":(2.,{("x",1):3.,("x",2):4.}),"b":(1.,{("x",1):3.,("x",2):4.})},{"a":1.,"b":-1.})
    assert z==(1.,{("x",1):0.,("x",2):0.})
    try:index([{"key":[1,2]},{"key":[1,2]}])
    except ValueError:pass
    else:raise AssertionError("duplicate key accepted")

def main():
    p=argparse.ArgumentParser()
    for k in ("design","birds","bird-result","plants","butterflies","out"):
        p.add_argument("--"+k,type=Path,required=True)
    args=p.parse_args();selftest()
    d,b,br,pl,bu=map(read,(args.design,args.birds,args.bird_result,args.plants,args.butterflies))
    if d["version"]!=bird.DESIGN_VERSION or bird.validate_geography(d["years"])!=sorted(tuple(k) for k in d["keys"]):raise ValueError("wrong design")
    if br["design_sha256"]!=digest(args.design) or br["bird_aggregates_sha256"]!=digest(args.birds):raise ValueError("bird receipt mismatch")
    if digest(args.plants)!="3c7bfbb3e7eeb0e2b7abfdcdf6bcf0d219e89b3b0811ac2430c4b7655e4aaa13" or not pl["exact_annual_counts_and_2025_moments_replay"]:raise ValueError("wrong plant annual source")
    if bu["version"]!="railstatus-butterfly-edge-annual-cells-v1" or not bu["exact_2025_full_half_trait_replay"] or not bu.get("exact_all_year_edge_replay") or not bu.get("joint_extension"):raise ValueError("butterfly replay/source missing")
    for k in ("obs_sha256","taxa_sha256"):
        if bu.get("original_"+k,bu[k])!=pl[k]:raise ValueError("historical source lineage differs")
    pm={y:index(pl["grids"][y]) for y in YEARS};em={y:index(bu["grids"]["200000"][y]) for y in YEARS}
    old=bird.fit(d,b)
    if old["status"]!="estimated":raise ValueError("bird model replay failed")
    for t,v in br["earlier_mean"].items():
        z=old["earlier_mean"][t]
        if abs(v["estimate"]-z["estimate"])>1e-9 or max(abs(x-y) for x,y in zip(v["interval95_approx"],z["interval95_approx"]))>1e-9:raise ValueError("bird model replay differs")
    replay=verify_plant(d,pm)
    print(json.dumps({"replay":{"height":replay,"bird":old["earlier_mean"]}}),flush=True)
    primary=panel(d,pm,b["years"],em,.25)
    strict=panel(d,pm,b["years"],em,.5)
    leave={c:panel(d,pm,b["years"],em,.25,c) for c in sorted(primary["continents"])}
    out={"version":"tetsu-common-functional-panel-v1","source_sha256":{k:digest(getattr(args,k)) for k in ("design","birds","bird_result","plants","butterflies")},"primary":primary,"coverage50":strict,"leave_continent_out":leave,
         "limits":"Retrospective same iNaturalist observations; plant-selected geography; no independent validation; different trait scales standardized by pooled cell-year SD only for paired differences; no causal effect, equivalence or movement inference."}
    args.out.parent.mkdir(parents=True,exist_ok=True);args.out.write_text(json.dumps(out,allow_nan=False))
    for k,v in (("primary",primary),("coverage50",strict)):
        print(json.dumps({k:{x:z for x,z in v.items() if x!="annual"}},allow_nan=False),flush=True)
    print(json.dumps({"leave_continent_out":{k:{x:z for x,z in v.items() if x not in ("annual","earlier_raw","earlier_standardized","paired_standardized_differences")} for k,v in leave.items()}}),flush=True)
if __name__=="__main__":main()
