#!/usr/bin/env python3
"""Exact archived road-versus-rail replay. No raw scans or new models."""
import argparse
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
from replay_archived_hwi_historical import verified_inputs, require

ROOT=Path(__file__).resolve().parents[1]
DOCS=ROOT/"docs/railway_edges"
MANIFEST=DOCS/"HWI_ROAD_REPLAY_MANIFEST_20261208.json"
TOL=1e-8

def compare(got,old,path="root"):
    """Match entire model output, including missing coefficients and diagnostics."""
    if isinstance(old,dict):
        require(isinstance(got,dict) and set(got)==set(old),path+": keys changed")
        return sum(compare(got[k],v,path+"."+k) for k,v in old.items())
    if isinstance(old,list):
        require(isinstance(got,list) and len(got)==len(old),path+": length changed")
        return sum(compare(x,y,path+f"[{i}]") for i,(x,y) in enumerate(zip(got,old)))
    if isinstance(old,float):
        require(isinstance(got,(float,int)) and not isinstance(got,bool)
                and math.isfinite(got) and math.isfinite(old)
                and abs(got-old)<=TOL,path+f": {got!r} != {old!r}")
    else:
        require(type(got)==type(old) and got==old,path+f": {got!r} != {old!r}")
    return 1

def panel_summary(p):
    output={"land":p["land"]}
    model_count=0
    for sample in ("historical_native","benchmark_2025_original_hwi_geography"):
        output[sample]={}
        for group,v in p[sample].items():
            main=v["models"]["block_FE"]["low_minus_high_jaccard"]
            models={}
            for model,m in main.items():
                models[model]={k:m.get(k) for k in
                    ("status","n_pairs","n_blocks","n_blocks_residual_active",
                     "n_blocks_residual_road","active_minus_inactive",
                     "active_minus_road","inactive_minus_road")}
                models[model]["active"] = m.get("effects",{}).get("cross_active_normal")
                models[model]["road"] = m.get("effects",{}).get(model)
            output[sample][group]={"n":v["n_pairs"],"models":models}
            for mode in v["models"].values():
                for target in mode.values():
                    model_count+=len(target)
    return output,model_count

def main():
    p=argparse.ArgumentParser()
    for k in ("archives","work","helpers","ne","climate","out"):
        p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--fetch",action="store_true")
    a=p.parse_args()
    m=json.loads(MANIFEST.read_text())
    require(m["version"]=="tetsu-hwi-road-replay-v1","Wrong manifest")
    ref=subprocess.check_output(["git","-C",str(a.helpers),"rev-parse","HEAD"],text=True).strip()
    require(ref==m["original_estimator"],"Wrong helper commit")
    files,inputs=verified_inputs(m,a.archives,a.work,a.fetch)
    require(len(inputs)==21,"Input archive count changed")
    old=json.loads(files["road_reference"].read_text())
    require(old["version"]=="hwi-grip4-crossing-comparator-v1","Wrong reference model")
    roads=a.work/"road_crossings"
    roads.mkdir(exist_ok=True)
    for i in range(1,8):
        shutil.copyfile(files[f"road_region_{i}"],roads/f"road_crossings_{i}.json")
    result=a.work/"replayed_road_models.json"
    args=[sys.executable,"-u",str((a.helpers/"scripts/analyze_global_hwi_road_crossings.py").resolve())]
    for k in ("historical","conditional","annual","split","prior","edges",
              "plant","rail","status","built","tree","road","population"):
        args.extend(["--"+k,str(files[k].resolve())])
    args.extend(["--ne",str(a.ne.resolve()),"--climate",str(a.climate.resolve()),
                 "--road-crossings",str(roads.resolve()),"--out",str(result.resolve())])
    subprocess.run(args,check=True,cwd=a.helpers/"scripts")
    got=json.loads(result.read_text())
    leaves=compare(got,old)
    panels=[]; models=0
    for panel in got["panels"]:
        s,n=panel_summary(panel);panels.append(s);models+=n
    require([p["land"] for p in panels]==[.5,.8],"Land thresholds changed")
    raw=panels[0]["historical_native"]["raw"]
    cond=panels[0]["historical_native"]["habitat_migration_standardized"]
    require(raw["n"]==693 and cond["n"]==396,"Primary support changed")
    require(cond["models"]["cross_primary_road"]["active_minus_road"] is None,
            "Original unsupported road contrast changed")
    require(models==96,"Unexpected model count")
    receipt={"version":"tetsu-hwi-road-replay-receipt-v1","status":"pass",
        "original_estimator":ref,"original_run":m["original_run"],
        "tolerance":TOL,"input_archives":inputs,"model_checks":models,
        "output_leaf_checks":leaves,"panels":panels,
        "scope":m["scope"]}
    a.out.parent.mkdir(parents=True,exist_ok=True)
    a.out.write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n")
    print("ROAD_REPLAY_REPORT "+json.dumps({k:v for k,v in receipt.items()
                                           if k!="input_archives"},allow_nan=False),flush=True)

if __name__=="__main__":
    main()
