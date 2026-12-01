#!/usr/bin/env python3
"""Re-run frozen US STB cohort for local land-cover compositional convergence.
No new geography, no date substitutions; preserve original forest/impervious outputs."""
import argparse, hashlib, json, math, sys, zipfile
from pathlib import Path
from collections import defaultdict
import numpy as np
from scipy.stats import t
import analyze_stb_glcfcs30d as stb
import analyze_japan_terminal_glcfcs30d as glc

OLD_SHA="01b4deb66a8b0ef06350da17ea0fec575a708bb2f3d4511eb728b42546d59163"
CODES=sorted(glc.VALID)
ORIGINAL=dict(glc.OUTCOMES)
FOREST=set(glc.FOREST)
WINDOWS=glc.windows
AGGREGATE=stb.aggregate
SUMMARIZE=glc.summarize

def tv(x,y):
    return float(np.abs(x-y).sum()/2)

def vectors(data,ep):
    p0,p1,q0,q1=ep
    result={}
    for zone in ("near","background"):
        v=[]
        for c in CODES:
            z=data[zone][f"lc_{c}"]
            a=z["pre1_cover"]; b=a+z["gap_per5"]*(q0-p1)/5
            f=np.array([a-z["pre5"],a,b,b+z["post5"]])
            assert abs((f[3]-f[1])*5/(q1-p1)-z["span_per5"])<1e-10
            v.append(f)
        x=np.array(v).T
        if np.min(x)<-1e-10 or np.max(np.abs(x.sum(axis=1)-1))>1e-10:raise ValueError("Invalid composition")
        result[zone]=x
    return result["near"],result["background"]

def component(n,b,i,j,years):
    # Positive means decreasing near-background dissimilarity.
    a,c=n[i],n[j];x,y=b[i],b[j]
    rate=5/years
    total=(tv(a,x)-tv(c,y))*rate
    near=.5*(tv(a,x)-tv(c,x)+tv(a,y)-tv(c,y))*rate
    background=.5*(tv(a,x)-tv(a,y)+tv(c,x)-tv(c,y))*rate
    if abs(total-near-background)>1e-12:raise ValueError("Convergence identity")
    return dict(total=total,near_component=near,background_component=background,
                near_turnover=tv(a,c)*rate,background_turnover=tv(x,y)*rate)

def site_metrics(n,b,ep):
    pre=component(n,b,0,1,5); span=component(n,b,1,3,ep[3]-ep[1])
    post=component(n,b,2,3,5)
    out={"baseline_distance":tv(n[1],b[1]),"last_distance":tv(n[3],b[3])}
    for k in pre:
        out[k+"_pre"]=pre[k];out[k+"_span"]=span[k];out[k+"_post"]=post[k]
        out[k+"_span_minus_pre"]=span[k]-pre[k]
        out[k+"_post_minus_pre"]=post[k]-pre[k]
    return out

def coarse(x):
    # Sensitivity: pool forest subclasses, keep all other original classes.
    keep=[i for i,c in enumerate(CODES) if c not in FOREST]
    forest=[i for i,c in enumerate(CODES) if c in FOREST]
    return np.column_stack((x[:,keep],x[:,forest].sum(axis=1)))

def extended_windows(*args,**kwargs):
    glc.OUTCOMES={**ORIGINAL,**{f"lc_{c}":{c} for c in CODES}}
    try:return WINDOWS(*args,**kwargs)
    finally:glc.OUTCOMES=ORIGINAL

def extended_aggregate(r,vals):
    out=AGGREGATE(r,vals)
    m=defaultdict(list)
    for v in vals:
        n,b=vectors(v,r["epoch"])
        for label,a,c in (("full",n,b),("forest_pooled",coarse(n),coarse(b))):
            for k,x in site_metrics(a,c,r["epoch"]).items():m[label+"_"+k].append(x)
    out["convergence"]={k:float(np.mean(v)) for k,v in m.items()}
    # Pre-early context, not post-treatment classification.
    out["forest_background_pre0"]=out["background"]["forest"]["pre1_cover"]-out["background"]["forest"]["pre5"]
    return out

CAPTURE={}
def capture(rows):
    if rows:CAPTURE[rows[0]["kind"]]=rows
    return SUMMARIZE(rows)

def interval(rows,k):
    blocks=defaultdict(list)
    for r in rows:blocks[tuple(r["block"])].append(r["convergence"][k])
    n=len(rows);g=len(blocks)
    out={"n_groups":n,"n_blocks":g}
    if n<glc.MIN_GROUPS or g<glc.MIN_BLOCKS:return dict(out,status="insufficient_support")
    x=np.array([np.mean(z) for z in blocks.values()])
    mu=float(x.mean());h=float(t.ppf(.975,g-1)*x.std(ddof=1)/math.sqrt(g))
    return dict(out,status="estimated",estimate=mu,interval95=[mu-h,mu+h],
        block_signs=[int((x>1e-10).sum()),int((x< -1e-10).sum()),int((np.abs(x)<=1e-10).sum())])

def read_prior(p):
    if hashlib.sha256(p.read_bytes()).hexdigest()!=OLD_SHA:raise ValueError("Prior STB artifact digest mismatch")
    with zipfile.ZipFile(p) as z:
        names=[n for n in z.namelist() if n.rsplit("/",1)[-1]=="stb_glcfcs30d.json"]
        if len(names)!=1:raise ValueError("Unexpected prior artifact member")
        return json.loads(z.read(names[0]))

def verify(a,b):
    for k in ("selection_qa","preoutcome_support","site_status","complete_support","geometry_only_matching_upper_bound","primary_matched_comparison"):
        if a[k]!=b[k]:raise ValueError("Original cohort/support mismatch: "+k)
    for kind in stb.KINDS:
        for name in ORIGINAL:
            for zone in ("near","background","delta"):
                for key,x in a["within_pathways"][kind]["effects"][name][zone].items():
                    y=b["within_pathways"][kind]["effects"][name][zone][key]
                    if any(x[k]!=y[k] for k in ("status","n_groups","n_blocks")):raise ValueError("Original support mismatch")
                    if x["status"]=="estimated" and max(abs(x["estimate"]-y["estimate"]),*(abs(i-j) for i,j in zip(x["interval95"],y["interval95"])))>1e-10:raise ValueError("Original effect mismatch")
    if a["catalog_receipt"]["sha256"]!=b["catalog_receipt"]["sha256"]:raise ValueError("Catalog changed")
    if set(a["tile_receipts"])!=set(b["tile_receipts"]):raise ValueError("Source tile set changed")
    for k in a["tile_receipts"]:
        if a["tile_receipts"][k]!=b["tile_receipts"][k]:raise ValueError("Source tile metadata changed")

def selftest():
    n=np.array([[1.,0.],[1.,0.],[.5,.5],[0.,1.]])
    b=np.tile([0.,1.],(4,1))
    r=site_metrics(n,b,(2000,2005,2007,2012))
    assert abs(r["total_span_minus_pre"]-5/7)<1e-12
    assert r["background_component_span_minus_pre"]==0
    r=site_metrics(b,n,(2000,2005,2007,2012))
    assert abs(r["background_component_span_minus_pre"]-5/7)<1e-12
    assert r["near_component_span_minus_pre"]==0
    stb.selftest();print("convergence decomposition synthetic tests passed",flush=True)

def main():
    p=argparse.ArgumentParser()
    for k in ("rail-dir","census","previous","out"):p.add_argument("--"+k,type=Path)
    p.add_argument("--self-test",action="store_true")
    a=p.parse_args();selftest()
    if a.self_test:return
    prior=read_prior(a.previous)
    a.out.parent.mkdir(parents=True,exist_ok=True)
    replay_path=a.out.with_name("stb_original_replay.json")
    glc.windows=extended_windows;stb.aggregate=extended_aggregate;glc.summarize=capture
    sys.argv=[sys.argv[0],"--rail-dir",str(a.rail_dir),"--census",str(a.census),"--out",str(replay_path)]
    stb.main()
    replay=json.loads(replay_path.read_text());verify(prior,replay)
    if {k:len(v) for k,v in CAPTURE.items()}!={"abandoned":89,"railbanked":45}:raise ValueError("Frozen complete support mismatch")
    effects={}
    for kind,rows in CAPTURE.items():
        keys=sorted(rows[0]["convergence"])
        out={"all":{k:interval(rows,k) for k in keys}}
        # Prespecified descriptive context, no threshold optimization.
        for label,rr in (("forest_background_ge50",[r for r in rows if r["forest_background_pre0"]>=.5]),("forest_background_lt50",[r for r in rows if r["forest_background_pre0"]<.5])):
            out[label]={k:interval(rr,k) for k in keys if k.endswith("span_minus_pre")}
        effects[kind]=out
    out={"version":"stb-local-composition-convergence-v1","original_replay":True,"original_artifact_sha256":OLD_SHA,
         "classes":CODES,"primary":"abandoned/all/full_total_span_minus_pre","effects":effects,
         "limits":["Administrative completion is not verified last train; contemporary map survivor selection","Retrospective new endpoint on same cohort, no independent replication","Near-background convergence is not ecological restoration; land-use conversion and background change possible","Shapley-style arithmetic decomposition not causal mediation","30m land cover classes, no species data or active-line control","Japan original temporal support insufficient; no worldwide extrapolation"]}
    a.out.write_text(json.dumps(out,allow_nan=False,indent=2))
    print(json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
