#!/usr/bin/env python3
"""Sensitivity of frozen HWI 537-boundary models to scoped map-status attributes.
Uses unchanged occurrence aggregates, original crossing algorithm, old source
edge counts, and authenticated grid-length correction. No raw records exported.
"""
import argparse
from collections import Counter
import json
import math
from pathlib import Path
import sys
import numpy as np
from pyproj import Geod, Transformer
from replay_archived_hwi_537_partition import (
    FRAME_SHA,GUILD_SHA,AGB_SHA,YEARS,load_zip,key,near,require,components,
    agb_lookup,agb_pair,replay,
)

EDGE_SHA="5fda63f30eb3c5e52dc50b7ebe7ba47592c63089fffa92cd943e4c726d95e3cd"
STATUS_SHA="7338892461cac193d17460cdefd905de007c63384d49d16ce832c55f3631c3c0"
DELTA_SHA="e751b401e04aba4cc5cfdd40149795e24c18965cde6b6110ff729e16ceb6b66b"
CATS=("active_normal","inactive_normal","subway","tram_lightrail")
GEOD=Geod(ellps="WGS84")
TF=Transformer.from_crs(4326,6933,always_xy=True)
W=200000
# Original status grid is rounded to five decimal km. At zero only, allow
# half a rounding unit plus the reported sub-mm global clipping residual.
ROUND_TOL=0.000011


def crossings(g, crossing_edges, tile):
    xx,yy=zip(*[(p[0],p[1]) for p in g.coords])
    if max(xx)-min(xx)>180:
        return set()
    x,y=TF.transform(xx,yy)
    require(all(math.isfinite(v) for v in (*x,*y)), "Nonfinite scoped geometry")
    if tile(min(x),min(y),W)==tile(max(x),max(y),W) and tile(min(x),min(y),W) is not None:
        return set()
    return crossing_edges(list(zip(x,y)),W)


def boundary_delta(paths, delta, scope_helpers):
    sys.path.append(str(scope_helpers.resolve()))
    from aggregate_scoped_rail_status_grid_delta import labels,split,STATUS
    from aggregate_world_rail_by_status_railstatus import category
    from sample_entire_global_GERS_railkm_WGS84_v368b import stream_source_rails,seg_m,original_rail_flags_at_fraction
    from aggregate_world_rail_boundary_crossings import crossing_edges,tile
    qa=Counter()
    oldlen,newlen=Counter(),Counter()
    change={c:Counter() for c in CATS}
    for row in stream_source_rails(paths):
        qa["world_rows"]+=1
        if not any(isinstance(f,dict) and f.get("between") is not None and set(f.get("values") or ())&STATUS for f in row.get("rail_flags") or ()):
            continue
        qa["scoped_status_rows"]+=1
        c=category(row) or "unassigned"
        part=labels(row,category,original_rail_flags_at_fraction)
        if not any(k!=c for _,_,k in part):
            continue
        qa["changed_rows"]+=1
        g,L=seg_m(row,GEOD)
        oldlen[c]+=L/1000
        # The original source excludes entire dateline-spanning segments.
        # Preserve that omission in both codings, including their subpieces.
        lon=[p[0] for p in g.coords]
        skip=max(lon)-min(lon)>180
        if skip:
            qa["changed_dateline_skipped"]+=1
        old=set() if skip or c not in CATS else crossings(g,crossing_edges,tile)
        if c in CATS:
            change[c].subtract(old)
        merged=[]
        for x,y,k in part:
            if merged and merged[-1][2]==k:
                merged[-1]=(merged[-1][0],y,k)
            else:
                merged.append((x,y,k))
        bycat={k:set() for k in CATS}
        for x,y,k in merged:
            h,m=split(g,x,y)
            newlen[k]+=m/1000
            if k in CATS and not skip:
                bycat[k].update(crossings(h,crossing_edges,tile))
        # Counts remain counts of source segments, not of split fragments.
        for k,v in bycat.items():
            change[k].update(v)
    require((qa["world_rows"],qa["scoped_status_rows"],qa["changed_rows"])==(2054855,24920,278),"Previous global correction census differs")
    for c in CATS:
        near(newlen[c]-oldlen[c],delta["original_to_scoped_total_delta_km"][c],1e-6)
    change={c:{p:n for p,n in v.items() if n} for c,v in change.items()}
    return change,dict(qa),{c:newlen[c]-oldlen[c] for c in CATS}


def grid_lookup(status,delta):
    old={c:{(r["source_equal_area_grid_ix"],r["source_equal_area_grid_iy"]):float(r["km"])
            for r in status["grids_km_by_category_and_width"][c][str(W)]} for c in CATS}
    d={tuple(r["key"]):r["delta_km"] for r in delta["grids"][str(W)]}
    require(len(d)==131,"Previous 200km grid correction differs")
    new={c:dict(v) for c,v in old.items()}
    clamped=Counter()
    for p,vals in d.items():
        for c in CATS:
            v=old[c].get(p,0.)+float(vals[c])
            if v<0:
                require(v>=-ROUND_TOL,"Corrected grid km negative beyond rounding tolerance")
                v=0.
                clamped[c]+=1
            new[c][p]=v
    # Active normal classification cannot remove an entire original active
    # segment. No old eligible endpoint may disappear.
    require(all(new["active_normal"].get(p,0)>0 for p,v in old["active_normal"].items() if v>0),
            "An old active-positive cell was lost")
    return old,new,d,dict(clamped)


def edge_lookup(edges,change):
    old={c:{key(r):int(r["crossing_source_segments"]) for r in edges["edges"][str(W)][c]} for c in CATS}
    new={c:dict(v) for c,v in old.items()}
    for c in CATS:
        for p,n in change[c].items():
            v=old[c].get(p,0)+n
            require(v>=0,"Corrected crossing count negative")
            if v:
                new[c][p]=v
            else:
                new[c].pop(p,None)
    return old,new


def update(r,grids,edges,mode,oldgrids,oldedges):
    v=dict(r)
    p=key(r)
    for c in CATS:
        a,b=[math.log1p(oldgrids[c].get(q,0.)) for q in p]
        near(r["mean_log_"+c],(a+b)/2,1e-9)
        near(r["diff_log_"+c],abs(a-b),1e-9)
        near(r["cross_"+c],float(oldedges[c].get(p,0)>0),1e-12)
        if mode in ("scoped_both","length_only"):
            a,b=[math.log1p(grids[c].get(q,0.)) for q in p]
            v["mean_log_"+c]=(a+b)/2
            v["diff_log_"+c]=abs(a-b)
        if mode in ("scoped_both","crossing_only"):
            v["cross_"+c]=float(edges[c].get(p,0)>0)
    require(all(grids["active_normal"].get(q,0)>0 for q in p),"Original active-positive support lost")
    return v


def paired_change(old,new,term):
    k=old[YEARS[0]]["keys"]
    require(all(old[y]["keys"]==new[y]["keys"]==k for y in YEARS),"Paired block support changed")
    diffs=np.array([new[y]["effects"][term]["estimate"]-old[y]["effects"][term]["estimate"] for y in YEARS])
    scores=np.stack([new[y]["effects"][term]["scores"]-old[y]["effects"][term]["scores"] for y in YEARS])
    cov=len(k)/(len(k)-1)*scores@scores.T
    est=float(diffs.mean())
    se=float(np.sqrt(max(0.,np.sum(cov)/len(YEARS)**2)))
    return {"estimate":est,"interval95_approx":[est-1.96*se,est+1.96*se]}


def models(rows,fields,oldg,newg,olde,newe):
    from analyze_world_railstatus_bird_temporal_influence import prepare,average
    out={}
    allfit={}
    for mode in ("original","scoped_both","crossing_only","length_only"):
        rr={y:[update(r,newg,newe,mode,oldg,olde) for r in rows[y]] for y in YEARS}
        out[mode]={}
        for target in ("g0_jaccard","g1_jaccard","low_minus_high","balanced_difference","imbalance_difference"):
            fit={y:prepare(rr[y],fields,target,False) for y in YEARS}
            if any(v is None for v in fit.values()):
                out[mode][target]={"status":"insufficient original model support"}
                continue
            allfit[(mode,target)]=fit
            q={term:average(fit,YEARS,term) for term in ("active","inactive","active_minus_inactive")}
            q.update(status="estimated",n_pairs=len(rr["2025"]),n_blocks=len(fit["2025"]["keys"]),
                     varying_active_blocks={y:fit[y]["residual_blocks"] for y in YEARS})
            if mode!="original":
                q["paired_change_from_original"]={t:paired_change(allfit[("original",target)],fit,t) for t in ("active","inactive","active_minus_inactive")}
            out[mode][target]=q
        # Arithmetic identity for linear component decomposition.
        a=out[mode]
        if all(a[t]["status"]=="estimated" for t in a):
            for term in ("active","inactive","active_minus_inactive"):
                near(a["g0_jaccard"][term]["estimate"]-a["g1_jaccard"][term]["estimate"],a["low_minus_high"][term]["estimate"])
                near(a["balanced_difference"][term]["estimate"]+a["imbalance_difference"][term]["estimate"],a["low_minus_high"][term]["estimate"])
    return out


def main():
    ap=argparse.ArgumentParser()
    for k in ("frame","guild","agb","edges","status","delta","rail-dir","census","scope-helpers","out"):
        ap.add_argument("--"+k,type=Path,required=True)
    a=ap.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    # Replay the frozen coefficients and covariance before changing exposures.
    replay(a.frame,a.guild,a.out/"baseline_replay.json")
    replay(a.frame,a.guild,a.out/"biomass_replay.json",a.agb)
    frame=load_zip(a.frame,FRAME_SHA,"frozen_hwi_537_frame.json")
    guild=load_zip(a.guild,GUILD_SHA,"bird_avonet_guilds.json")
    agb=load_zip(a.agb,AGB_SHA,"ESA_CCI_woody_AGB_2020_2024.json")
    edge=load_zip(a.edges,EDGE_SHA,"direct_boundary_crossings.json")
    status=load_zip(a.status,STATUS_SHA,"world_rail_km_by_status_100km_200km.json")
    delta=load_zip(a.delta,DELTA_SHA,"scoped_rail_status_grid_delta.json")
    require(edge["source_verified"] and edge["release"]==status["source_Overture_release"]=="2026-11-18.0","Source release mismatch")
    require(delta["version"]=="global-scoped-status-grid-delta-v1","Grid-delta schema mismatch")
    from build_global_Overture_physical_connector_components_v361 import validate_files
    paths=validate_files(a.rail_dir,json.loads(a.census.read_text()))
    change,qa,length_change=boundary_delta(paths,delta,a.scope_helpers)
    oldg,newg,affected,clamped=grid_lookup(status,delta)
    olde,newe=edge_lookup(edge,change)
    fields=tuple(frame["model_fields"])
    from analyze_world_railstatus_bird_avonet_connectivity import PRED,EFF_PAIR
    require(fields==PRED+tuple(f"g{i}_"+k for i in (0,1) for k in EFF_PAIR),"Original fields changed")
    look=agb_lookup(agb)
    rows={}
    src={y:{key(r):r["guilds"] for r in guild["pairs"][y]} for y in YEARS}
    for y in YEARS:
        rr=[]
        for r in frame["years"][y]:
            p=key(r)
            lo=components(src[y][p]["low_HWI"]);hi=components(src[y][p]["high_HWI"])
            near(hi[0]-lo[0],r["difference_jaccard"],1e-12)
            v=dict(r,a=p[0],b=p[1],block=tuple(r["block"]),g0_jaccard=lo[0],g1_jaccard=hi[0],
                   low_minus_high=lo[0]-hi[0],balanced_difference=lo[1]-hi[1],imbalance_difference=lo[2]-hi[2])
            v.update(agb_pair(v,look))
            rr.append(v)
        require(len(rr)==len({key(r) for r in rr})==537,"Frozen pair support mismatch")
        rows[y]=rr
    base=rows["2025"]
    def state(g,p):
        return tuple(int(g[c].get(p,0)>0) for c in CATS[:2])
    fixed={key(r) for r in base}
    changed_flags={c:sum((olde[c].get(p,0)>0)!=(newe[c].get(p,0)>0) for p in fixed) for c in CATS}
    changed_counts={c:sum(olde[c].get(p,0)!=newe[c].get(p,0) for p in fixed) for c in CATS}
    transitions=Counter(str(state(olde,p))+" -> "+str(state(newe,p)) for p in fixed)
    km_pairs=sum(any(q in affected for q in key(r)) for r in base)
    # Upper bound on newly eligible HWI pair support. The original candidate
    # geography and guild gate are frozen. A candidate newly active at both
    # endpoints could still fail land/climate/effort/geographic requirements.
    common=set.intersection(*(set(v) for v in src.values()))
    def guild_ok(p):
        return all({"low_HWI","high_HWI"}<=set(src[y][p]) for y in YEARS)
    def active(g,p):
        return all(g["active_normal"].get(q,0)>0 for q in p)
    newly=[p for p in common if guild_ok(p) and not active(oldg,p) and active(newg,p)]
    report={"scope":"Map-status scope sensitivity, not an operational history or independent ecological replication.",
            "source_census":qa,"delta_length_km":length_change,
            "changed_crossing_count_edges_global":{c:len(change[c]) for c in CATS},
            "changed_flags_on_537":changed_flags,"changed_counts_on_537":changed_counts,
            "status_transitions_on_537":dict(transitions),
            "n_pairs_touching_affected_length_cells":km_pairs,"rounding_negative_clamps":clamped,
            "newly_active_guild_candidate_pairs_upper_bound":len(newly),
            "original_sample_expansion_possible":bool(newly),
            "full_sample_limit":"If upper bound is positive, full corrected eligible geography requires the original environmental support reconstruction; no expansion model is inferred from the fixed frame.",
            "models_original_covariates":models(rows,fields,oldg,newg,olde,newe),
            "models_biomass":models(rows,fields+("agb_mean","agb_gap"),oldg,newg,olde,newe)}
    (a.out/"scoped_hwi_results.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    compact={k:v for k,v in report.items() if not k.startswith("models_")}
    for k in ("models_original_covariates","models_biomass"):
        compact[k]={m:{t:({q:v[q] for q in ("status","active_minus_inactive","paired_change_from_original","varying_active_blocks") if q in v}) for t,v in r.items()} for m,r in report[k].items()}
    print("SCOPED_HWI_RESULT "+json.dumps(compact,allow_nan=False),flush=True)


if __name__=="__main__":
    main()
