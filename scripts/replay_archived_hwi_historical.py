#!/usr/bin/env python3
"""Reconstruct the historical native land50 HWI evidence, with fixed archived inputs.

Run the frozen historical estimator's source checks and 2025 benchmark.
Replace only the first native-panel callback with the selected exact replay
and stop after that callback. No changes to the original data construction,
group thresholds, weighting, estimator or support gates.
"""
import argparse
from collections import Counter
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys
from zipfile import ZipFile

from replay_archived_hwi_537_partition import agb_lookup, agb_pair

ROOT = Path(__file__).resolve().parents[1]
DOCS = ROOT / "docs/railway_edges"
MANIFEST = DOCS / "HWI_HISTORICAL_REPLAY_MANIFEST_20261208.json"
TOL = 1e-8

def require(ok, msg):
    if not ok:
        raise ValueError(msg)

def near(a, b, name):
    require(math.isfinite(a) and math.isfinite(b) and abs(a-b) <= TOL,
            f"{name}: {a!r} != {b!r}")

def effect(actual, expected, key):
    if expected is None:
        require(actual is None, key + ": support changed")
        return
    require(actual is not None, key + ": effect disappeared")
    near(actual["estimate"], expected["estimate"], key + " estimate")
    for i, (a, b) in enumerate(zip(actual["interval95_approx"],
                                   expected["interval95_approx"])):
        near(a,b,key+f" endpoint {i}")

def compare_model(actual, expected, key):
    require(actual["status"] == expected["status"], key+": status mismatch")
    for k in ("n_pairs","n_blocks","n_endpoints","n_cross_active",
              "n_cross_inactive","n_blocks_residual_active"):
        if k in expected:
            require(actual.get(k) == expected[k], key+": "+k)
    if expected["status"] == "estimated":
        require(set(actual["effects"]) == set(expected["effects"]),
                key+": effect names")
        for k,v in expected["effects"].items():
            effect(actual["effects"][k],v,key+":"+k)
        effect(actual["active_minus_inactive"],
               expected["active_minus_inactive"],key+":status contrast")

def sign_reverse(e):
    if e is None: return None
    return {"estimate":-e["estimate"],
            "interval95_approx":[-e["interval95_approx"][1],
                                 -e["interval95_approx"][0]]}

def receipt_model(model, active):
    d={k:v for k,v in model.items() if k in ("status","n_pairs","n_blocks",
                                            "n_blocks_residual_active","n_endpoints")}
    if model["status"]=="estimated":
        d["active"]=sign_reverse(model["effects"][active])
        d["active_minus_inactive"]=sign_reverse(model["active_minus_inactive"])
    return d

def verified_inputs(m, directory, work, fetch):
    files={}; checks=[]
    work.mkdir(parents=True,exist_ok=True)
    directory.mkdir(parents=True,exist_ok=True)
    for a in m["archives"]:
        role=a["role"]; p=directory/(role+".zip")
        if fetch and not p.exists():
            with p.open("wb") as f:
                subprocess.run(["gh","api",
                    f"repos/zuizui0223/tetsu/actions/artifacts/{a['id']}/zip"],
                    stdout=f,check=True)
        raw=p.read_bytes()
        require(len(raw)==a["bytes"] and hashlib.sha256(raw).hexdigest()==a["sha256"],
                "Wrong archived ZIP: "+role)
        with ZipFile(p) as z:
            require(z.testzip() is None,"ZIP CRC failure: "+role)
            members=[n for n in z.namelist() if Path(n).name==a["member"]]
            require(len(members)==1,"Wrong member: "+role)
            dest=work/(role+".json")
            dest.write_bytes(z.read(members[0]))
            files[role]=dest
        checks.append({"role":role,"artifact":a["id"],"bytes":len(raw),
                       "sha256":a["sha256"],"crc":"pass"})
    return files,checks

class NativeReplayDone(Exception):
    pass

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--archives",type=Path,required=True)
    p.add_argument("--work",type=Path,required=True)
    p.add_argument("--helpers",type=Path,required=True)
    p.add_argument("--ne",type=Path,required=True)
    p.add_argument("--climate",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--fetch",action="store_true")
    a=p.parse_args()
    m=json.loads(MANIFEST.read_text())
    require(m["version"]=="tetsu-hwi-historical-replay-v1","Bad manifest")
    actual_ref=subprocess.check_output(["git","-C",str(a.helpers),
                                         "rev-parse","HEAD"],text=True).strip()
    require(actual_ref==m["original_estimator"],"Wrong helper revision")
    files,inputs=verified_inputs(m,a.archives,a.work,a.fetch)
    expected=json.loads(files["reference"].read_text())
    require(expected["version"]=="railstatus-avonet-heldback-2018-22-hwi-connectivity-v1",
            "Wrong historical model output")
    old=expected["panels"][0]
    require(old["land"]==.5,"Wrong native panel")
    prior=old["historical_native"]
    require(prior["n_raw"]==693 and prior["conditioned"]["habitat_x_migration"]["n"]==396,
            "Stored historical support changed")
    target_agb=json.loads((DOCS/"global_200km_edge_results.json").read_text())["historical_habitat_migration"]
    require(target_agb["n"]==396,"Stored AGB target support changed")
    agb=agb_lookup(json.loads(files["agb"].read_text()))
    sys.path.insert(0,str(a.helpers.resolve()/"scripts"))
    import analyze_world_railstatus_bird_historical_hwi as h
    require(Path(h.__file__).resolve().is_relative_to(a.helpers.resolve()),
            "Estimator imported outside pinned checkout")
    receipt={"version":"tetsu-hwi-historical-replay-receipt-v1",
             "status":"started","original_estimator":actual_ref,
             "original_run":m["original_run"],"input_artifacts":inputs,
             "original_external_sha256":{"ne":h.ORIGINAL_NE_SHA,"climate":h.WORLDCLIM_SHA},
             "tolerance":TOL,"scope":m["scope"],"checks":{}}
    def save():
        a.out.parent.mkdir(parents=True,exist_ok=True)
        a.out.write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n")
    def verify_native(rows,gg):
        # First call from the original main is native land50, after source
        # assertions, frozen geography construction and 2025 benchmark.
        require(len(rows)==old["n_full_historical"],"Native base support changed")
        raw=[z for r in rows if (z:=h.guild_pair(r,gg[r["a"],r["b"]],h.HWI)) is not None]
        require(len(raw)==693,"Raw support changed")
        keys={(r["a"],r["b"]) for r in raw}
        require(len(keys)==693,"Duplicate raw boundary")
        weights={k:w for k in sorted(keys) if (w:=h.weights(gg[k],tuple(h.AXES)))}
        cond=[h.standardized(r,gg[r["a"],r["b"]],weights[r["a"],r["b"]])
              for r in rows if (r["a"],r["b"]) in weights]
        old_cond=prior["conditioned"]["habitat_x_migration"]
        require(len(cond)==len(weights)==396,"Conditional support changed")
        require({(r["a"],r["b"]) for r in cond}==set(weights),"Conditional keys mismatch")
        # JSON object keys were stringified in the original archived output.
        require({str(k):v for k,v in Counter(map(len,weights.values())).items()}
                ==old_cond["strata_per_pair"],"Stratum counts changed")
        require(dict(Counter(ax for w in weights.values() for ax in w))
                ==old_cond["pairs_by_stratum"],"Stratum composition changed")
        checks=receipt["checks"]
        for label,panel,models,targets in (
            ("raw",raw,prior["unadjusted"],
             ("g0_jaccard","g1_jaccard","difference_jaccard","difference_simpson")),
            ("conditional",cond,old_cond["models"],
             ("g0_jaccard","g1_jaccard","difference_jaccard","difference_simpson",
              "raw_difference_jaccard","standardized_minus_raw_jaccard"))):
            for mode,fields,endpoint in (("block_FE",h.FIELDS,False),
                                          ("endpoint_FE",h.END,True)):
                for target in targets:
                    key="/".join((label,mode,target))
                    got=h.fit(panel,target,endpoint,fields)
                    compare_model(got,models[mode][target],key)
                    # For group-specific responses report original fit signs;
                    # only group contrasts reverse to low-minus-high.
                    checks[key]={"status":got["status"],"matched":True,
                                 "n_pairs":got["n_pairs"],
                                 "n_blocks":got["n_blocks"],
                                 "n_blocks_residual_active":got.get("n_blocks_residual_active"),
                                 "source_sign":"high-minus-low for differences; unchanged for individual groups",
                                 "effects":got.get("effects"),
                                 "active_minus_inactive":got.get("active_minus_inactive")}
        r=checks["conditional/block_FE/difference_jaccard"]
        require(r["n_blocks_residual_active"]==23,"Conditional residual blocks changed")
        native=sign_reverse(r["active_minus_inactive"])
        effect(native,target_agb["native"],"published 396 without AGB")
        rawsame=checks["conditional/block_FE/raw_difference_jaccard"]
        delta=checks["conditional/block_FE/standardized_minus_raw_jaccard"]
        near(r["effects"][h.ACTIVE]["estimate"],
             rawsame["effects"][h.ACTIVE]["estimate"]+delta["effects"][h.ACTIVE]["estimate"],
             "same-support additive identity")
        # Replay previously reported biomass adjustment, using exactly the
        # same mean and absolute difference of endpoint log1p 2020 AGB.
        receipt["status"]="historical_native_replayed"
        receipt["native_status_low_minus_high"]=native
        receipt["summary_low_minus_high"]={
            "raw_status":sign_reverse(checks["raw/block_FE/difference_jaccard"]["active_minus_inactive"]),
            "raw_endpoint_status":sign_reverse(checks["raw/endpoint_FE/difference_jaccard"]["active_minus_inactive"]),
            "conditional_status":native,
            "conditional_active":sign_reverse(r["effects"][h.ACTIVE]),
            "same_support_raw_active":sign_reverse(rawsame["effects"][h.ACTIVE]),
            "standardization_change_active":sign_reverse(delta["effects"][h.ACTIVE])}
        save()
        agb_rows=[dict(r,**agb_pair(r,agb)) for r in cond]
        require(len(agb_rows)==396,"AGB row loss")
        got=h.fit(agb_rows,"difference_jaccard",False,h.FIELDS+("agb_mean","agb_gap"))
        require(got["status"]=="estimated" and got["n_pairs"]==396,
                "Previously reported AGB model unsupported")
        observed=sign_reverse(got["active_minus_inactive"])
        receipt["agb_comparison"]={"actual":observed,"expected":target_agb["add_agb"],
                                   "n":got["n_pairs"],"residual_active_blocks":got["n_blocks_residual_active"]}
        save()
        effect(observed,target_agb["add_agb"],"published 396 + AGB")
        receipt["status"]="pass"
        receipt["agb_comparison"]["matched"]=True
        receipt["model_checks"]=len(checks)
        receipt["original_source_assertions"]="passed through first native land50 panel"
        save()
        print("HISTORICAL_REPLAY_REPORT "+json.dumps({
            k:v for k,v in receipt.items() if k not in ("checks","input_artifacts")
        },allow_nan=False),flush=True)
        raise NativeReplayDone()
    # Preserve original main's source validation and reconstruction, only
    # substitute the first native-panel reporting callback.
    h.panel=verify_native
    args=["historical_replay"]
    for role in ("historical","conditional","annual","split","prior","edges",
                 "plant","rail","status","built","tree","road","population"):
        args.extend(["--"+role,str(files[role].resolve())])
    args.extend(["--ne",str(a.ne.resolve()),"--climate",str(a.climate.resolve()),
                 "--out",str((a.work/"unused_original_output.json").resolve())])
    old_argv=sys.argv
    try:
        sys.argv=args
        h.main()
    except NativeReplayDone:
        pass
    finally:
        sys.argv=old_argv
    require(receipt["status"]=="pass","Historical replay did not complete")

if __name__=="__main__":
    main()
