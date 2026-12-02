#!/usr/bin/env python3
"""Frozen measured habitat-type comparison on original butterfly support."""
import json,sys,math,collections
from pathlib import Path
import numpy as np
import analyze_native_context_transfer as old
import analyze_native_transport_information as ti
import audit_butterfly_coverage_selection as bc
import sample_butterfly_stratified_habitat as sat

Y=old.Y
LAM=old.LAM
P=.1
MODES=ti.MODES
CATS=sat.CATS
DRAWS=199
SEED=20261202
FIELDS=("natural_edge_difference","dependent_edge_difference","all_edge_difference","built_center_difference")
CONTRASTS={"type_vs_base":("base","type"),"type_vs_all_edge":("all_edge","type"),"all_edge_vs_base":("base","all_edge"),"built_vs_base_secondary":("base","built")}
FRAMES=[]

def poparg(k):
    i=sys.argv.index(k);p=Path(sys.argv[i+1]);del sys.argv[i:i+2];return p
def capture(rows,road,contrast):
    f,d=old.annual_data(rows,road)
    FRAMES.append((f,d,road))
    return {"status":"native_source_replayed","n_cells":sum(len(v[1]) for v in d[Y[0]].values()),"n_blocks":len(d[Y[0]])}

def cells(data):
    return {i for v in data[Y[0]].values() for i in v[3]}

def verify_inputs(g,h,geometry_path):
    if g["version"]!="butterfly-stratified-habitat-geometry-v1" or h["version"]!="butterfly-stratified-habitat-v1":raise ValueError("wrong habitat versions")
    if h["geometry_sha256"]!=sat.digest(geometry_path) or g["frame_sha256"]!=sat.FRAME_SHA:raise ValueError("geometry identity changed")
    assert g["qa"]["frame_cells"]==500 and g["qa"]["length_eligible_cells"]==470 and g["qa"]["selected_cells"]==200
    gm={tuple(r["cell"]):r for r in g["selected"]};hm={tuple(r["cell"]):r for r in h["cells"]}
    assert len(gm)==len(hm)==200 and set(gm)==set(hm)
    allr={tuple(r["cell"]):r for r in g["all_frame_cells"]}
    assert len(allr)==500 and {k for k,r in allr.items() if r["selected"]}==set(gm)
    complete={}
    n_total=0
    for k,r in hm.items():
        assert sat.block(r)==sat.block(gm[k])==sat.block(allr[k])
        counts=[];built=[]
        for c in CATS:
            q=r["status"][c];n=q["measured_n"];n_total+=n
            assert q["geometry_n"]==gm[k]["status"][c]["geometry_n"]
            assert n+sum(q["errors"].values())==q["geometry_n"] and 0<=n<=8
            for m in sat.METRICS:
                if not 0<=q["sums"][m]<=n+1e-10:raise ValueError("invalid satellite count")
                if n and abs(q["means"][m]-q["sums"][m]/n)>1e-10:raise ValueError("mean mismatch")
            x=[q["sums"][m] for m in ("natural_edge","dependent_edge","all_edge")]
            if any(abs(v-round(v))>1e-10 for v in x) or abs(x[0]+x[1]-x[2])>1e-10:raise ValueError("edge classifier identity")
            for m in ("natural_edge","dependent_edge","all_edge","tree_center"):
                if abs(q["sums_sq"][m]-q["sums"][m])>1e-10:raise ValueError("binary count squares")
            counts.append([round(x[0]),round(x[1]),n-round(x[2])])
            built.append(q["means"]["built_center"] if n else None)
        if all(r["status"][c]["measured_n"]==8 for c in CATS):
            complete[k]={"counts":counts,"built_difference":built[0]-built[1],"continent":r["continent"],"block":sat.block(r)}
    assert n_total==h["qa"]["measured_points"]==3192
    assert len(complete)==197 and len({r["block"] for r in complete.values()})==37
    physical=sat.summarize(list(hm.values()))
    if physical!=h["physical_contrast"]:raise ValueError("original physical estimate replay changed")
    return allr,complete,physical

def replay_native(f,d,ref):
    idx=tuple(range(len(f)))
    maxerr=0.
    for lam in LAM:
        coeff=bc.train(d,{"base":np.array(idx)},lam)
        ks,loss=bc.evaluate(d,{"base":np.array(idx)},coeff)
        for mode in MODES:
            actual=float(bc.arr(ks,loss,"base",mode).mean())
            expected=ref["secondary_condition_other_urban_rail"]["mse"]["full"][str(lam)][mode]
            maxerr=max(maxerr,abs(actual-expected))
    if maxerr>1e-12:raise ValueError("native full-model MSE drift")
    return maxerr

def restrict(d,allowed):
    inds={k:np.array([i for i,c in enumerate(v[3]) if c in allowed],int) for k,v in d[Y[0]].items()}
    singleton=[v[3][int(ii[0])] for k,ii in inds.items() if len(ii)==1 for v in (d[Y[0]][k],)]
    selected={k:v for k,v in inds.items() if len(v)>=2}
    return bc.subset(d,selected),singleton

def exposures(complete,keys,rng=None):
    vals={}
    for k in sorted(keys):
        r=complete[k];cnt=np.asarray(r["counts"],float)
        if cnt.shape!=(2,3) or not np.all(cnt.sum(axis=1)==8):raise ValueError("invalid complete counts")
        alpha=cnt+.5
        v=alpha/alpha.sum(axis=1)[:,None] if rng is None else np.stack([rng.dirichlet(a) for a in alpha])
        dd=v[0]-v[1]
        vals[k]=np.array([dd[0],dd[1],dd[0]+dd[1],r["built_difference"]])
    return vals

def append(d,vals):
    out={y:{} for y in Y}
    for y in Y:
        for k,(x,t,z,ids) in d[y].items():
            v=np.array([vals[i] for i in ids]);v-=v.mean(axis=0)
            out[y][k]=(np.column_stack([x,v]),t,z,ids)
    return out

def losses(d,n,lam):
    cols={"base":np.arange(n),"type":np.arange(n+2),"all_edge":np.r_[np.arange(n),n+2],"built":np.r_[np.arange(n),n+3]}
    coef=bc.train(d,cols,lam)
    return bc.evaluate(d,cols,coef)

def metrics(ev,bootstrap=True):
    ks,l=ev
    z={}
    for name,(a,b) in CONTRASTS.items():
        z[name]={}
        for mode in MODES:
            x,y=bc.arr(ks,l,a,mode),bc.arr(ks,l,b,mode)
            v={"relative_gain":float(1-y.mean()/x.mean()),"baseline_mse":float(x.mean()),"candidate_mse":float(y.mean())}
            if bootstrap:
                v.update(range95=old.boot_summary(x,y)["fixed_fold_loss_resampling_range95"],blocks_improved=int((y<x).sum()))
            z[name][mode]=v
    return z

def gain_sensitivity(d,n,complete,keys):
    rng=np.random.default_rng(SEED)
    res={c:{m:[] for m in MODES} for c in CONTRASTS if c!="built_vs_base_secondary"}
    for i in range(DRAWS):
        val=exposures(complete,keys,rng)
        z=metrics(losses(append(d,val),n,P),False)
        for c in res:
            for m in MODES:res[c][m].append(z[c][m]["relative_gain"])
    return {"draws":DRAWS,"seed":SEED,"summary":{c:{m:{"median":float(np.median(v)),"range95":np.quantile(v,[.025,.975]).tolist(),"fraction_positive":float(np.mean(np.array(v)>0))} for m,v in mm.items()} for c,mm in res.items()},"draw_values":res}

def quant(x):
    x=np.asarray(x,float)
    return {"mean":float(x.mean()),"sd":float(x.std()),"q05_50_95":np.quantile(x,[.05,.5,.95]).tolist()}

def describe(d,complete,keys,vals):
    out={f:quant([vals[k][i] for k in sorted(keys)]) for i,f in enumerate(FIELDS)}
    for j,c in enumerate(CATS):
        out[c]={}
        for i,m in enumerate(("natural_edge","dependent_edge","neither")):
            out[c][m+"_counts"]=dict(collections.Counter(str(complete[k]["counts"][j][i]) for k in keys))
    out["worst_case_independent_binomial_se_fraction"]=math.sqrt(.25/8)
    out["worst_case_independent_binomial_se_difference"]=math.sqrt(.5/8)
    return out

def main():
    geometry=poparg("--geometry");habitat=poparg("--habitat");ref=poparg("--transport-reference");output=poparg("--biological-out")
    g,h,t=sat.read(geometry),sat.read(habitat),sat.read(ref)
    allr,complete,physical=verify_inputs(g,h,geometry)
    if t["version"]!="native-transport-information-butterfly-v1":raise ValueError("wrong reference")
    old.cv=capture;old.butterfly()
    assert len(FRAMES)==3
    f,d,road=FRAMES[1];native=cells(d)
    if len(native)!=513 or len(d[Y[0]])!=42 or not set(allr)<=native:raise ValueError("native support changed")
    maxerr=replay_native(f,d,t["results"]["100000_0.8_0.5"])
    d,singleton=restrict(d,set(complete));keys=cells(d)
    assert keys|set(singleton)==set(complete)
    qa={"native_cells":len(native),"mapped_dual_cells":len(allr),"length_eligible_cells":g["qa"]["length_eligible_cells"],
        "selected_cells":len(g["selected"]),"complete_satellite_cells":len(complete),"excluded_singleton_cells":len(singleton),
        "analysis_cells":len(keys),"analysis_blocks":len(d[Y[0]]),"continents":dict(collections.Counter(complete[k]["continent"] for k in keys)),
        "native_mse_replay_error":maxerr}
    print(json.dumps({"support":qa,"physical_replay":physical},allow_nan=False),flush=True)
    out={"version":"butterfly-measured-habitat-biological-v1","support":qa,"physical_replay":physical,
        "source_sha256":{"geometry":sat.digest(geometry),"habitat":sat.digest(habitat),"transport_reference":sat.digest(ref)},
        "limits":"Selected 100-km landscape CWM; not local use or independent butterfly census. Same time mismatch, no causal recovery. Smoothed finite counts and Dirichlet working sensitivity not design-based error correction. Fixed fold ranges conditional on overlapping fits."}
    if len(keys)<100 or len(d[Y[0]])<20:
        out["status"]="insufficient_fixed_support";sat.write(output,out);return
    val=exposures(complete,keys)
    data=append(d,val);n=len(f)
    results={str(lam):metrics(losses(data,n,lam)) for lam in LAM}
    decisions={}
    for c in CONTRASTS:
        p=results[str(P)][c]
        criteria={"spatial_positive":p["spatial"]["relative_gain"]>0,"crossyear_positive":p["spatiotemporal"]["relative_gain"]>0,
                  "both_same_year_positive":all(p[y+"_to_"+y]["relative_gain"]>0 for y in Y),
                  "all_spatial_penalties_positive":all(results[str(l)][c]["spatial"]["relative_gain"]>0 for l in LAM),
                  "spatial_range_positive":p["spatial"]["range95"][0]>0}
        decisions[c]=dict(criteria,all_pass=all(criteria.values()))
    summary=describe(d,complete,keys,val)
    print(json.dumps({"primary":results[str(P)],"spatial_penalties":{str(l):{c:results[str(l)][c]["spatial"]["relative_gain"] for c in CONTRASTS} for l in LAM},"decisions":decisions,"exposures":summary},allow_nan=False),flush=True)
    sens=gain_sensitivity(d,n,complete,keys)
    print(json.dumps({"dirichlet_sensitivity":{"draws":sens["draws"],"summary":sens["summary"]}},allow_nan=False),flush=True)
    out.update(status="estimated",comparisons=results,decisions=decisions,exposure_summary=summary,dirichlet_sensitivity=sens,
        analysis_cells=[{"cell":list(k),"counts":complete[k]["counts"],"smoothed_differences":val[k].tolist()} for k in sorted(keys)],
        model_fields={"base":list(f),"type":list(f)+list(FIELDS[:2]),"all_edge":list(f)+[FIELDS[2]],"built_secondary":list(f)+[FIELDS[3]]})
    sat.write(output,out)
if __name__=="__main__":main()
