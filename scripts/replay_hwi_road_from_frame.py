#!/usr/bin/env python3
"""Replay the original 2025 land50 raw road benchmark without re-extracting climate.

This checks a strict subset of the full 96-model road replay, not a
replacement for the original historical 693/396 comparisons.
"""
import argparse
import json
from pathlib import Path
import shutil
import subprocess
import sys
from replay_archived_hwi_historical import verified_inputs,require
from replay_archived_hwi_road import compare
from replay_archived_hwi_537_partition import key,near

ROOT=Path(__file__).resolve().parents[1]
MANIFEST=ROOT/"docs/railway_edges/HWI_ROAD_FRAME_REPLAY_MANIFEST_20261208.json"

def read(p):return json.loads(p.read_text())

def main():
    p=argparse.ArgumentParser()
    for k in ("archives","work","helpers","out"):
        p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--fetch",action="store_true")
    a=p.parse_args()
    m=read(MANIFEST)
    require(m["version"]=="tetsu-hwi-road-frame-replay-v1","Wrong manifest")
    ref=subprocess.check_output(["git","-C",str(a.helpers),"rev-parse","HEAD"],text=True).strip()
    require(ref==m["original_estimator"],"Wrong pinned helper")
    files,inputs=verified_inputs(m,a.archives,a.work,a.fetch)
    require(len(inputs)==11,"Input count changed")
    frame,guild,hist,old=map(read,(files["frame"],files["guild"],files["historical"],files["road_reference"]))
    require(frame["version"]=="frozen-hwi-537-model-frame-v1" and frame["n"]==537,
            "Wrong frame")
    require(guild["version"]=="railstatus-avonet-bird-guild-observer-beta-v1" and
            guild["exact_full_pair_replay"] and guild["width"]==200000 and
            guild["guild_half_gate"]==[10,3,5],"Wrong original guild source")
    require(old["version"]=="hwi-grip4-crossing-comparator-v1" and old["panels"][0]["land"]==.5,
            "Wrong road reference")
    require(hist["exact_2025_full_and_joint_guild_replay"] and
            all(guild[k]==hist[k] for k in ("obs_sha256","taxa_sha256","split_seed")),
            "Original source identity mismatch")
    sys.path.insert(0,str(a.helpers.resolve()/"scripts"))
    import analyze_global_hwi_road_crossings as h
    require(tuple(frame["model_fields"])==h.FIELDS,"Original model fields changed")
    original={key(r):r for r in guild["pairs"]["2025"]}
    historical={key(r):r for r in hist["pairs"]["2025"]}
    roads=a.work/"road_crossings"
    roads.mkdir(exist_ok=True)
    for i in range(1,8):
        shutil.copyfile(files[f"road_region_{i}"],roads/f"road_crossings_{i}.json")
    by,receipts=h.combine(roads,h.candidates(files["historical"]))
    compare(receipts,old["road_receipts"],"road_source_receipts")
    rows=[]
    for r in frame["years"]["2025"]:
        k=key(r)
        for g in h.HWI:
            require(original[k]["guilds"][g]==historical[k]["guilds"][g],
                    "2025 original historical HWI group mismatch")
        base=dict(r,a=k[0],b=k[1],block=tuple(r["block"]))
        z=h.guild_pair(base,historical[k],h.HWI)
        require(z is not None,"Missing supported guild")
        for f in (*h.FIELDS,"difference_jaccard"):
            near(float(z[f]),float(r[f]),1e-12)
        rows.append(z)
    require(len(rows)==len({key(r) for r in rows})==537,"Frame support changed")
    got=h.compare_road(rows,by)
    expected=old["panels"][0]["benchmark_2025_original_hwi_geography"]["raw"]
    leaves=compare(got,expected,"2025.land50.raw")
    models=sum(len(v) for mode in got["models"].values() for v in mode.values())
    require(models==12,"Wrong benchmark model count")
    j=got["models"]["block_FE"]["low_minus_high_jaccard"]
    summary={name:{k:v.get(k) for k in ("status","n_pairs","n_blocks_residual_active",
                  "n_blocks_residual_road","active_minus_inactive","active_minus_road")}
             for name,v in j.items()}
    receipt={"version":"tetsu-hwi-road-frame-replay-receipt-v1","status":"pass",
        "original_estimator":ref,"original_run":m["original_run"],
        "n_pairs":537,"model_checks":models,"output_leaf_checks":leaves,
        "input_archives":inputs,"tolerance":1e-8,"summary":summary,
        "scope":m["scope"]}
    a.out.parent.mkdir(parents=True,exist_ok=True)
    a.out.write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n")
    print("ROAD_FRAME_REPLAY_REPORT "+json.dumps(receipt,allow_nan=False),flush=True)

if __name__=="__main__":
    main()
