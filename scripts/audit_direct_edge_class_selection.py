#!/usr/bin/env python3
"""Retrospective diagnostic of the frozen direct-edge result; no imagery or new observations."""
import argparse, json, math, statistics as st, hashlib, zipfile
from collections import defaultdict
from pathlib import Path

DIGEST_EDGE="244141adba644c1bafc8c9bda132a8a939129f96db6b4aaa0bf7f1e6021878e2"
DIGEST_COVER="6b2369db014fab2a2dcab48172282f19b0fb48dfd53990e30cb66f04934e211c"
def readzip(p,digest,member):
    b=p.read_bytes()
    if hashlib.sha256(b).hexdigest()!=digest:raise ValueError("ZIP digest mismatch")
    with zipfile.ZipFile(p) as z:
        names=[n for n in z.namelist() if n.rsplit("/",1)[-1]==member]
        if len(names)!=1:raise ValueError("Unexpected artifact members")
        return json.loads(z.read(names[0]))
def block_summary(rows,fn):
    groups=defaultdict(list)
    for r in rows:groups[tuple(r["block1000"])].append(fn(r))
    x=[st.mean(v) for v in groups.values()]
    if not x:return {"n":0,"blocks":0}
    m=st.mean(x)
    ans={"n":len(rows),"blocks":len(x),"estimate":m,"status":"estimated" if len(rows)>=50 and len(x)>=20 else "descriptive_only"}
    if len(x)>1:
        se=st.stdev(x)/math.sqrt(len(x))
        ans["interval95_approx"]=[m-1.96*se,m+1.96*se]
        ans["loo_block_range"]=[min(st.mean(x[:i]+x[i+1:]) for i in range(len(x))),max(st.mean(x[:i]+x[i+1:]) for i in range(len(x)))]
        ans["positive_negative_zero_blocks"]=[sum(v>1e-10 for v in x),sum(v< -1e-10 for v in x),sum(abs(v)<=1e-10 for v in x)]
    return ans
def check(got,expected):
    if got["n"]!=expected.get("pairs",expected.get("n_pairs")) or got["blocks"]!=expected.get("blocks",expected.get("n_blocks")) or abs(got["estimate"]-expected["estimate"])>1e-10 or any(abs(a-b)>1e-10 for a,b in zip(got["interval95_approx"],expected["interval95_approx"])):raise ValueError("Original estimate failed replay")
def main():
    p=argparse.ArgumentParser()
    for k in ("edge-zip","cover-zip","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    e=readzip(a.edge_zip,DIGEST_EDGE,"direct_forest_edge.json")
    c=readzip(a.cover_zip,DIGEST_COVER,"local_worldcover.json")
    assert e["version"]=="paired-rail-forest-edge-v1" and c["version"]=="railstatus-local-worldcover-2021-v1"
    er={r["draw"]:r for r in e["rows"]};cr={r["draw"]:r for r in c["pairs"]}
    assert len(er)==len(cr)==126 and set(er)==set(cr)
    assert all(er[k]["block1000"]==cr[k]["block1000"] for k in er)
    ok=[r for r in er.values() if all("rail" in r[k] for k in ("active","inactive"))]
    ctrl=[r for r in ok if all(all(z in r[k] for z in ("control_left","control_right")) for k in ("active","inactive"))]
    assert len(ok)==78 and len(ctrl)==55
    targets=("any_edge","two_sided","one_sided","forest_flank","forest_available","open_center","built_center")
    def v(r,s,z,d,k):return r[s][z][d][k]
    def near(r,d,k):return v(r,"active","rail",d,k)-v(r,"inactive","rail",d,k)
    def bg(r,d,k):return st.mean(v(r,"active",z,d,k)-v(r,"inactive",z,d,k) for z in ("control_left","control_right"))
    def spatial(r,d,k):return near(r,d,k)-bg(r,d,k)
    for d in ("all_open","natural_open"):
        for k in targets:
            check(block_summary(ok,lambda r:near(r,d,k)),e["result"]["effects"][d][k]["active_minus_inactive"])
            check(block_summary(ctrl,lambda r:spatial(r,d,k)),e["result"]["effects"][d][k]["difference_in_spatial_contrasts"])
    decomposition={}
    for k in ("any_edge","two_sided","one_sided"):
        for r in ok:
            for s in ("active","inactive"):
                for z,values in r[s].items():
                    assert -1e-10<=values["all_open"][k]-values["natural_open"][k]<=1+1e-10
        for name,rr,fn in (("rail",ok,near),("spatial",ctrl,spatial)):
            res={d:block_summary(rr,lambda r:fn(r,d,k)) for d in ("all_open","natural_open")}
            res["crop_or_built_dependent"]=block_summary(rr,lambda r:fn(r,"all_open",k)-fn(r,"natural_open",k))
            assert abs(res["all_open"]["estimate"]-res["natural_open"]["estimate"]-res["crop_or_built_dependent"]["estimate"])<1e-12
            decomposition[k+"_"+name]=res
    complete=[r for r in cr.values() if all(r[s]["status"]=="complete" for s in ("active","inactive"))]
    assert len(complete)==123
    kept={r["draw"] for r in ok}
    controls={r["draw"] for r in ctrl}
    strata={"all":complete,"edge_retained":[r for r in complete if r["draw"] in kept],"edge_excluded":[r for r in complete if r["draw"] not in kept],"controls_retained":[r for r in complete if r["draw"] in controls]}
    selection={}
    for name,rr in strata.items():
        selection[name]={}
        for k in ("tree","grass","built","crop"):
            def f(r,s,z):return r[s][z]["fractions"][k]
            fn=lambda r:f(r,"active","near")-f(r,"inactive","near")-f(r,"active","background")+f(r,"inactive","background")
            selection[name][k]=block_summary(rr,fn)
            if name=="all":
                check(selection[name][k],c["primary"]["effects"][k]["difference_in_differences"])
    out={"version":"edge-class-selection-diagnostic-v1","source_sha256":[DIGEST_EDGE,DIGEST_COVER],"replayed":True,"decomposition":decomposition,"selection":selection,
      "limits":["Retrospective arithmetic decomposition; crop or built is a threshold-dependent classification component, not causal attribution or pure artificial cover.","Same fixed frame, selection by tangent/geometry; strata may differ geographically and are not independent confirmation.","Small excluded strata descriptive; intervals not adjusted for multiplicity, leave-one-block ranges not confidence intervals.","2021 imagery versus 2026 status; no dated recovery, no new road comparison."]}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,allow_nan=False,indent=2));print(json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
