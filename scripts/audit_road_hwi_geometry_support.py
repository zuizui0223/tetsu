#!/usr/bin/env python3
"""Outcome-blind support audit for the 537-boundary habitat measurement.

Road triple support diagnostic reuses existing aggregate land-cover outputs.
No new imagery, no model fit to bird outcome, no modified geometry gate.
"""
import argparse, collections, hashlib, json, math, statistics, zipfile
from pathlib import Path
DIGESTS={
    "frame":("808f304ca21276b6c0f76d8ee4ed802d68a7b2088f7e099c8ff72e0f5f5b5f6f","frozen_hwi_537_frame.json"),
    "cross":("3bce84ef5a7f7889e2fcc21ea6eec68033f16aafcbcca828a4c73759e5c1a911","hwi_crossing_edge_geometry.json"),
    "single":("dc48493c8e5c4b521e1b5ad8c376d0520364005e5acab5f67da7d2d820a7cfdc","single_tangent_edge.json"),
    "road":("2d7d4521ef23d065d3fe076f152e121547b3e2b0ae8c361fd07a16e7e91c0bb7","matched_road_rail_edge.json")}
CATS=("active_normal","inactive_normal")
def load(p,typ):
    h,name=DIGESTS[typ]
    if hashlib.sha256(p.read_bytes()).hexdigest()!=h:raise ValueError("Source ZIP hash mismatch: "+typ)
    with zipfile.ZipFile(p) as z:
        names=[n for n in z.namelist() if n.rsplit("/",1)[-1]==name]
        if len(names)!=1:raise ValueError("Unexpected ZIP member: "+typ)
        return json.loads(z.read(names[0]))
def key(r):
    return tuple(sorted((tuple(r["a"]),tuple(r["b"]))))
def reasons(v):
    if v["n_crossing"]==0:return "no_crossing"
    if v["n_surface_eligible"]==0:return "no_surface_eligible"
    if v["n_selected"]!=min(3,v["n_surface_eligible"]):raise ValueError("Selected count mismatch")
    if sum(v["geometry_status"].values())!=v["n_selected"]:raise ValueError("Geometry counts mismatch")
    if v["complete_geometry"]:
        if v["geometry_status"].get("complete",0)!=v["n_selected"]:raise ValueError("Incomplete marked complete")
        return "complete_positive"
    failures=sorted(k for k,n in v["geometry_status"].items() if k!="complete" and n>0)
    if not failures:raise ValueError("Missing reason")
    return "+".join(failures)
def possible(v,allowed):
    # Hypothetical geometry-only upper bound, not recovered observations.
    # Surface-ineligible crossings cannot be resolved by a tangent correction.
    if v["complete_geometry"]:return True
    if not v["n_surface_eligible"]:return False
    return all(k in allowed or k=="complete" for k,n in v["geometry_status"].items() if n>0)
def supports(keys,frame,cross):
    by=collections.defaultdict(set)
    by_cont=collections.Counter()
    for k in keys:
        r=frame[k];v=cross[k]["status"]
        by[(r["continent"],tuple(r["block"]))].add(int(v["active_normal"]["n_crossing"]>0))
        by_cont[r["continent"]]+=1
    return {"boundaries":len(keys),"blocks":len(by),"active_varying_blocks":sum(len(v)>1 for v in by.values()),"continents":dict(by_cont)}
def crossing_audit(frame,geo):
    if frame["version"]!="frozen-hwi-537-model-frame-v1" or geo["version"]!="macro-hwi-crossing-edge-feasibility-v1":raise ValueError("Wrong input versions")
    ff={key(r):r for r in frame["years"]["2025"]};cc={key(r):r for r in geo["rows"]}
    assert len(ff)==len(cc)==537 and set(ff)==set(cc)
    for k,r in ff.items():
        for c in CATS:
            assert int(cc[k]["status"][c]["n_crossing"]>0)==int(r["cross_"+c]>0)
    ok=[k for k,r in cc.items() if all(r["status"][c]["complete_geometry"] for c in CATS)]
    full=supports(list(ff),ff,cc);ret=supports(ok,ff,cc)
    assert full["blocks"]==72 and ret["boundaries"]==283 and ret["blocks"]==57 and ret["active_varying_blocks"]==18
    out={"full":full,"retained":ret,"excluded":supports([k for k in ff if k not in set(ok)],ff,cc),
         "by_status":{},"joint_reason_counts":{},"hypothetical_geometry_only_upper_bounds":{}}
    joint=collections.Counter()
    for k,r in cc.items():joint[tuple(reasons(r["status"][c]) for c in CATS)]+=1
    out["joint_reason_counts"]=[{"active":a,"inactive":b,"boundaries":n} for (a,b),n in sorted(joint.items())]
    all_fail=set()
    for c in CATS:
        rows=[r["status"][c] for r in cc.values()]
        statuses=collections.Counter(reasons(v) for v in rows)
        positive=[v for v in rows if v["n_crossing"]>0]
        sample=collections.Counter()
        for v in rows:sample.update(v["geometry_status"])
        all_fail.update(k for k in sample if k!="complete")
        out["by_status"][c]={"boundary_reasons":dict(statuses),"sample_reasons":dict(sample),
            "positive_boundaries":len(positive),"surface_eligible_positive":sum(v["n_surface_eligible"]>0 for v in positive),
            "selected_segments":sum(v["n_selected"] for v in rows),
            "selected_complete_segments":sample["complete"]}
    for label,allowed in [("distance_failures_only",{"no_eligible_elementary_segment"}),("all_tangent_failures",all_fail)]:
        ks=[k for k,r in cc.items() if all(possible(r["status"][c],allowed) for c in CATS)]
        out["hypothetical_geometry_only_upper_bounds"][label]=supports(ks,ff,cc)
    return out
def metric(r,d,m):
    return r["active"]["rail"][d][m]-r["inactive"]["rail"][d][m]
def summarize(rows,fn):
    by=collections.defaultdict(list)
    for r in rows:by[tuple(r["block1000"])].append(fn(r))
    x=[statistics.mean(v) for v in by.values()]
    out={"pairs":len(rows),"blocks":len(x)}
    if len(x)>1:
        mu=statistics.mean(x);h=1.96*statistics.stdev(x)/math.sqrt(len(x))
        out.update(estimate=mu,interval95_approx=[mu-h,mu+h],descriptive_only=len(rows)<50 or len(x)<20)
    return out
def road_audit(single,road):
    assert single["version"]=="paired-rail-single-transect-v2" and road["version"]=="matched-road-rail-edge-v1"
    allrows={r["draw"]:r for r in single["rows"] if all("rail" in r[s] for s in ("active","inactive"))}
    matched={r["draw"]:r for r in road["rows"]}
    assert len(allrows)==124 and len(matched)==60 and set(matched)<=set(allrows)
    for k,r in matched.items():
        assert r["block1000"]==allrows[k]["block1000"]
        for c in ("active","inactive"):assert r[c]==allrows[k][c]
    ans={}
    for d,m in [("all_open","any_edge"),("all_open","two_sided"),("all_open","built_center"),("all_open","forest_available"),("natural_open","any_edge")]:
        f=lambda r:metric(r,d,m)
        full=summarize(list(allrows.values()),f);keep=summarize(list(matched.values()),f);drop=summarize([r for k,r in allrows.items() if k not in matched],f)
        for got,orig in [(full,single["result"]["effects"][d][m]["active_minus_inactive"]),(keep,road["effects"][d+"_"+m]["active_minus_inactive"])]:
            assert got["pairs"]==orig["pairs"] and got["blocks"]==orig["blocks"]
            assert abs(got["estimate"]-orig["estimate"])<1e-10
            assert max(abs(a-b) for a,b in zip(got["interval95_approx"],orig["interval95_approx"]))<1e-10
        ans[d+"_"+m]={"all":full,"retained":keep,"excluded":drop}
    return {"rail_contrasts":ans,"road_selection_counts":road["geometry_counts"],
            "road_classes":road["road_classes"]}
def main():
    p=argparse.ArgumentParser()
    for k in (*DIGESTS,"out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();d={k:load(getattr(a,k),k) for k in DIGESTS}
    ans={"version":"edge-road-hwi-geometry-support-audit-v1","input_sha256":{k:v[0] for k,v in DIGESTS.items()},
         "crossing_support":crossing_audit(d["frame"],d["cross"]),"road_support":road_audit(d["single"],d["road"]),
         "limits":["Hypothetical recovery counts are upper bounds, not actual measurement","No biological response accessed or fitted in the geometry audit","Selected vs excluded rail contrasts are descriptive comparisons with shared blocks, not independent strata tests","No lower support gates, no new imagery or recovery claim"]}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(ans,indent=2,allow_nan=False))
    print(json.dumps(ans,allow_nan=False),flush=True)
if __name__=="__main__":main()
