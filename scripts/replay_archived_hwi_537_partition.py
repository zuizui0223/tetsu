#!/usr/bin/env python3
"""Replay the archived 537-boundary HWI baseline and exploratory partition.

No new samples, predictors, thresholds or biological estimands.
Use the exact two previously generated ZIP archives and original estimator.
Optional --agb verifies the already reported 2020 woody-AGB model on the same frame.
The log1p endpoint mean and absolute gap are frozen from the existing plant-bird code.
"""
import argparse
from collections import Counter
import hashlib
import json
import math
from pathlib import Path
from zipfile import ZipFile

FRAME_SHA = "808f304ca21276b6c0f76d8ee4ed802d68a7b2088f7e099c8ff72e0f5f5b5f6f"
GUILD_SHA = "27c3547c272415fd1c2837225fbab6f38c501c694dc7ff3ee8eec427821133e2"
AGB_SHA = "4bb22b00236eae01332ba322519b4c8bafe0a4e37249d7810c51aa3eb065ea43"
AGB_DOI = "10.5285/6429d1aafe1e43b9b414e4a5a7f8b903"
YEARS = ("2023", "2024", "2025")
TOL = 1e-8
ROOT = Path(__file__).resolve().parents[1]
DOCS = ROOT / "docs" / "railway_edges"

def require(ok, why):
    if not ok:
        raise ValueError(why)

def load_zip(path, digest, basename):
    raw = path.read_bytes()
    require(hashlib.sha256(raw).hexdigest() == digest, "ZIP SHA256 mismatch: " + str(path))
    with ZipFile(path) as z:
        names = [n for n in z.namelist() if n.rsplit("/", 1)[-1] == basename]
        require(len(names) == 1, "Wrong ZIP member: " + basename)
        return json.loads(z.read(names[0]))

def key(row):
    return tuple(row["a"]), tuple(row["b"])

def near(x, y, tol=TOL):
    require(math.isfinite(x) and math.isfinite(y) and abs(x-y) <= tol,
            f"Mismatch: {x} vs {y}")

def components(group):
    values = []
    for i,j in ((0,1),(1,0)):
        ac,bc = group["split_counts_a"][i],group["split_counts_b"][j]
        for counts in (ac,bc):
            require(all(x>=y for x,y in zip(counts,(10,3,5))), "Guild support gate failed")
        na,nb = ac[2],bc[2]
        o = group["split_similarity"][f"{i}{j}"]
        a = o["shared"]
        b,c = na-a,nb-a
        require(all(isinstance(v,int) and v>=0 for v in (a,b,c)), "Invalid species counts")
        require(a+b+c == o["union"] and min(na,nb)>0, "Union/gate mismatch")
        J = a/(a+b+c)
        T = a/(a+2*min(b,c))
        S = a/min(na,nb)
        near(J,o["jaccard"],1e-12)
        near(S,o["simpson_similarity"],1e-12)
        near(T,S/(2-S),1e-12)
        values.append((J,T,J-T))
    return tuple(math.fsum(v[k] for v in values)/2 for k in range(3))

def compare(actual, expected):
    near(actual["estimate"],expected["estimate"])
    require(actual["years"]==expected["years"],"Years mismatch")
    for a,b in zip(actual["interval95_approx"],expected["interval95_approx"]):
        near(a,b)
    for a,b in zip(actual["annual_covariance"],expected["annual_covariance"]):
        for x,y in zip(a,b):
            near(x,y)

def self_test():
    # Opposite observer halves with differing richness; nonlinear transform before averaging.
    g = {"split_counts_a":[[10,3,5],[10,3,8]],
         "split_counts_b":[[10,3,5],[10,3,7]],"split_similarity":{}}
    for i,j,a in ((0,1,2),(1,0,4)):
        na,nb=g["split_counts_a"][i][2],g["split_counts_b"][j][2]
        g["split_similarity"][f"{i}{j}"]={"shared":a,"union":na+nb-a,
                   "jaccard":a/(na+nb-a),"simpson_similarity":a/min(na,nb)}
    J,T,R=components(g)
    near(J,(2/10+4/9)/2,1e-12)
    near(T,(2/8+4/6)/2,1e-12)
    near(J,T+R,1e-12)
    # Nonzero denominators even if no species shared.
    for i,j in ((0,1),(1,0)):
        na,nb=g["split_counts_a"][i][2],g["split_counts_b"][j][2]
        g["split_similarity"][f"{i}{j}"]={"shared":0,"union":na+nb,"jaccard":0.,"simpson_similarity":0.}
    require(components(g)==(0.,0.,0.),"Zero-sharing test")
    # Verify fail-closed behavior for an inconsistent source row.
    g["split_similarity"]["01"]["union"]+=1
    try:
        components(g)
    except ValueError:
        return
    raise ValueError("Invalid row was accepted")

def agb_lookup(archive):
    require(archive["version"]=="railstatus-ESA-CCI-v7-10km-woody-agb-2020-2024-v1"
            and archive["DOI"]==AGB_DOI and set(archive["grids"])=={"2020","2024"},
            "Wrong AGB source or epoch")
    source=archive["grids"]["2020"]["200000"]
    lookup={(r["source_equal_area_grid_ix"],r["source_equal_area_grid_iy"]):r for r in source}
    require(len(lookup)==len(source),"Duplicate AGB cells")
    return lookup

def agb_pair(row,lookup):
    cells=[lookup[tuple(row[k])] for k in ("a","b")]
    for c in cells:
        require(math.isfinite(c["agb_Mg_ha"]) and c["agb_Mg_ha"]>=0
                and 0<c["valid_area_m2"]<=200000**2*1.000001,"Invalid AGB support")
    # No support or model tuning: use exact original 537 keys, as in the saved result.
    a,b=[math.log1p(c["agb_Mg_ha"]) for c in cells]
    return {"agb_mean":(a+b)/2,"agb_gap":abs(a-b)}

def replay(frame_path,guild_path,out,agb_path=None):
    from analyze_world_railstatus_bird_temporal_influence import prepare, average
    from analyze_world_railstatus_bird_avonet_connectivity import PRED, EFF_PAIR
    frame=load_zip(frame_path,FRAME_SHA,"frozen_hwi_537_frame.json")
    guild=load_zip(guild_path,GUILD_SHA,"bird_avonet_guilds.json")
    require(frame["version"]=="frozen-hwi-537-model-frame-v1" and frame["n"]==537,"Wrong frame")
    require(guild["version"]=="railstatus-avonet-bird-guild-observer-beta-v1" and
            guild["exact_full_pair_replay"] and guild["width"]==200000 and
            guild["guild_half_gate"]==[10,3,5],"Wrong guild source")
    fields=tuple(frame["model_fields"])
    require(fields==PRED+tuple(f"g{i}_"+k for i in (0,1) for k in EFF_PAIR),"Design changed")
    agb=None
    if agb_path is not None:
        agb=load_zip(agb_path,AGB_SHA,"ESA_CCI_woody_AGB_2020_2024.json")
        lookup=agb_lookup(agb)
        fields=fields+("agb_mean","agb_gap")
    rows={}
    for y in YEARS:
        source={key(r):r["guilds"] for r in guild["pairs"][y]}
        require(len(source)==len(guild["pairs"][y]),"Duplicate guild pair")
        result=[]
        for r in frame["years"][y]:
            p=key(r)
            lo=components(source[p]["low_HWI"]); hi=components(source[p]["high_HWI"])
            near(hi[0]-lo[0],r["difference_jaccard"],1e-12)
            v=dict(r,a=p[0],b=p[1],block=tuple(r["block"]),
                   g0_jaccard=lo[0],g1_jaccard=hi[0],low_minus_high=lo[0]-hi[0],
                   balanced_difference=lo[1]-hi[1],imbalance_difference=lo[2]-hi[2])
            if agb is not None:
                v.update(agb_pair(v,lookup))
            near(v["low_minus_high"],v["balanced_difference"]+v["imbalance_difference"],1e-12)
            result.append(v)
        require(len(result)==len({key(r) for r in result})==537,"Support changed")
        rows[y]=result
    base_keys={key(r) for r in rows[YEARS[0]]}
    require(all({key(r) for r in rows[y]}==base_keys for y in YEARS),"Pair keys changed")
    def boundary_status(annual):
        return {key(row): (row["cross_active_normal"], row["cross_inactive_normal"]) for row in annual}
    status = boundary_status(rows[YEARS[0]])
    require(all(boundary_status(rows[y]) == status for y in YEARS), "Mapped status changed")
    require(all(value in (0, 1) for pair in status.values() for value in pair), "Nonbinary crossing")
    counts = Counter(status.values())
    status_counts = {name: counts[flags] for name, flags in
                     (("active_only", (1, 0)), ("inactive_only", (0, 1)),
                      ("both", (1, 1)), ("neither", (0, 0)))}
    effects={}
    for target in ("g0_jaccard","g1_jaccard","low_minus_high","balanced_difference","imbalance_difference"):
        m={y:prepare(rows[y],fields,target,False) for y in YEARS}
        require(all(x is not None and len(x["keys"])==72 and x["residual_blocks"]==29 for x in m.values()),
                "Original model support not reproduced")
        require(all(m[y]["keys"]==m[YEARS[0]]["keys"] for y in YEARS),"Cluster keys changed")
        effects[target]={term:average(m,YEARS,term)
                         for term in ("active","inactive","active_minus_inactive")}
        if target == "low_minus_high":
            annual_status = {}
            for year in YEARS:
                annual = average(m, (year,), "active_minus_inactive")
                annual_status[year] = {k: annual[k] for k in ("estimate", "interval95_approx")}
            near(math.fsum(v["estimate"] for v in annual_status.values()) / len(YEARS),
                 effects[target]["active_minus_inactive"]["estimate"])
    mode="biomass" if agb is not None else "original"
    group=json.loads((DOCS/"hwi_group_components.json").read_text())[mode]
    partition=json.loads((DOCS/"hwi_similarity_partition.json").read_text())[mode]
    global_results=json.loads((DOCS/"global_200km_edge_results.json").read_text())
    primary=(global_results["woody_biomass"]["adjusted"] if agb is not None
             else global_results["replay"]["baseline"])
    checks=[]
    for t in group:
        for term in group[t]:
            compare(effects[t][term],group[t][term])
            checks.append(t+"/"+term)
    for t in partition:
        compare(effects[t]["active_minus_inactive"],partition[t])
        checks.append("partition/"+t)
    for t,term in (("status","active_minus_inactive"),("active","active"),("inactive","inactive")):
        compare(effects["low_minus_high"][term],primary[t])
        checks.append("global/"+t)
    report={"status":"reproduced", "n_pairs":537,"n_blocks":72,"varying_active_blocks":29,
            "frame_zip_sha256":FRAME_SHA,"guild_zip_sha256":GUILD_SHA,
            "original_estimator_ref":"f778fd07eff06a3b8fce5690688c3419276f2132",
            "years":list(YEARS),"tolerance":TOL,"checks":checks,
            "annual_low_minus_high_active_minus_inactive":annual_status,
            "mapped_crossings_on_fixed_boundaries":status_counts,
            "effects":effects,"mode":mode,
            "scope":"Existing "+mode+" model and decomposition; no raw occurrence rescan or new hypotheses."}
    if agb is not None:
        report["agb"]={"archive_sha256":AGB_SHA,"doi":AGB_DOI,"epoch":2020,
                       "source_sha256":agb.get("source_sha256"),
                       "source_url":agb.get("source_url"),
                       "resolution_m":200000,"covariates":["mean(log1p(AGB))","absolute difference(log1p(AGB))"],
                       "n_pairs_each_year":537,"support":"same original keys; no missing-to-zero or subset changes"}
    out.parent.mkdir(parents=True,exist_ok=True)
    out.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print(json.dumps(report,allow_nan=False))

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--self-test",action="store_true")
    p.add_argument("--frame",type=Path)
    p.add_argument("--guild",type=Path)
    p.add_argument("--out",type=Path)
    p.add_argument("--agb",type=Path)
    a=p.parse_args()
    self_test()
    if a.self_test:
        print("partition self-test PASS (synthetic counts, not empirical replay)")
    else:
        require(all((a.frame,a.guild,a.out)),"--frame, --guild, --out required")
        replay(a.frame,a.guild,a.out,a.agb)

if __name__=="__main__":
    main()
