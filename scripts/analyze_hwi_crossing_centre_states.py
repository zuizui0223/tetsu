"""Compare mapped status after standardizing observed centre-cover composition.

The 532 boundary frame is fixed. The richer original regression is primary;
compact context and BBS are sensitivity panels. Common composition weights
are fixed on the full panel before estimation, not refit after block deletion.
"""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t
from threadpoolctl import threadpool_limits
from analyze_hwi_crossing_habitat_prediction import prepare, read_zip, FRAME_SHA
from analyze_hwi_earthenv_spatial_configuration import build_frame
from analyze_hwi_landscape_mixing import panel,support
from analyze_bbs_rail_validation import estimate
from build_bbs_rail_validation import CONTEXT,CROSS

CATS=("active_normal","inactive_normal")
STATES=("built","natural_open","tree","other")
SHA="91e0cc684b16f6cfa23a8fc31ea1ef5845fed44e748fc06c84e316e740849c18"

def model(df,kind,fields,primary):
    q=support(df); a=df[df.year.eq(2023)]
    z={"support":q,"state_support":{}}
    for c in CATS:
        p=a[a["cross_"+c]>0]
        z["state_support"][c]={s:{"nonzero":int((p[c+"_"+s]>1e-10).sum()),
            "pure":int((p[c+"_"+s]>1-1e-10).sum()),
            "varying_blocks":int((p.groupby("block")[c+"_"+s].agg(lambda x:x.max()-x.min())>1e-10).sum()),
            "mean":float(p[c+"_"+s].mean())} for s in STATES}
    good=[s for s in STATES if all(z["state_support"][c][s]["pure"]>=10 and
        z["state_support"][c][s]["varying_blocks"]>=5 for c in CATS)]
    z["supported_pure_states"]=good
    if (q["pairs"]<30 or q["informative_blocks"]<5 or len(good)<2 or
        min(q["varying_crossing_blocks"])<(20 if primary else 2)):
        z["status"]="insufficient state and geography support";return z
    # All three nonreference state slopes must have within-positive crossing
    # variation. Otherwise the full mixture contrast is not supported.
    if min(z["state_support"][c][s]["varying_blocks"] for c in CATS for s in STATES[:3])<5:
        z["status"]="insufficient full-state model support";return z
    w=np.array([min(z["state_support"][c][s]["mean"] for c in CATS) if s in good else 0 for s in STATES])
    assert w.sum()>0
    w/=w.sum()
    z["common_composition"]=dict(zip(STATES,w.tolist()))
    targets=[kind+"_"+s for s in ("difference","low","high")]
    terms=CROSS+[c+"_"+s for c in CATS for s in STATES[:3]]
    controls=list(dict.fromkeys([x for x in fields if x not in CROSS]+
                    ["log_cross_count_"+c for c in CATS]+["log_selected_"+c for c in CATS]))
    groups=[b for b,n in a.groupby("block").size().items() if n>1]
    def fit(d):
        base=estimate(d,controls,CROSS,targets)
        adj=estimate(d,controls,terms,targets)
        if base is None or adj is None:return None
        out={}
        for j,k in enumerate(("difference","low","high")):
            raw=base[0,j]-base[1,j]
            v=adj[0,j]-adj[1,j]
            slopes=adj[2:5,j]-adj[5:8,j]
            standardized=v+w[:3]@slopes
            out.update({k+"_baseline":raw,k+"_standardized":standardized,
                k+"_standardized_minus_baseline":standardized-raw})
            for s in good:
                out[k+"_status_contrast_"+s]=v+(slopes[STATES.index(s)] if s!="other" else 0)
            for i,s in enumerate(good):
                for u in good[i+1:]:
                    out[k+"_"+s+"_minus_"+u]=out[k+"_status_contrast_"+s]-out[k+"_status_contrast_"+u]
        return out
    full=fit(df)
    if full is None:z["status"]="rank deficient";return z
    loo=[fit(df[df.block.map(lambda b:b!=g)]) for g in groups]
    def interval(k,v):
        if len(groups)<3 or any(x is None for x in loo):return None
        a=np.array([x[k] for x in loo])
        se=np.sqrt((len(a)-1)*np.mean((a-a.mean())**2))
        h=t.ppf(.975,len(a)-1)*se
        return [float(v),float(v-h),float(v+h)]
    z["estimable_deletions"]=sum(x is not None for x in loo)
    z["estimates"]={k:interval(k,v) for k,v in full.items()}
    return z

def run(frame,measurement,out):
    f=read_zip(frame,FRAME_SHA,"frozen_hwi_537_frame.json")
    g=json.loads(measurement.read_text())
    assert g["original_measurement_sha256"]==SHA and g["original_geometry_and_receipts_replayed"]
    _,_,qa=prepare(f,g)
    assert qa["boundaries"]==532 and qa["active_varying_blocks"]==27
    raw={tuple(sorted((tuple(r["a"]),tuple(r["b"])))):r for r in g["rows"]}
    rich={int(y):{tuple(sorted((tuple(r["a"]),tuple(r["b"])))):r for r in f["years"][y]}
          for y in ("2023","2024","2025")}
    fields=list(f["model_fields"])
    d=[]
    for r in build_frame().to_dict("records"):
        m=raw[r["edge"]]["status"]
        if not all(m[c].get("complete_raster",False) for c in CATS):continue
        a=rich[r["year"]][r["edge"]]
        assert abs(r["photo_difference"]+a["difference_jaccard"])<1e-10
        r.update({k:float(a[k]) for k in fields})
        for c in CATS:
            v=m[c];n=v["n_crossing"]
            if n:
                x,y=v["measurement"]["all_open"],v["measurement"]["natural_open"]
                p=[x["center_built_majority"],y["open_center"],x["center_tree_majority"]]
                assert all(0<=u<=1 for u in p) and sum(p)<=1+1e-10
                p.append(max(0.,1-sum(p)))
            else:p=[0.]*4
            assert abs(sum(p)-int(n>0))<1e-10
            r.update({c+"_"+s:float(u) for s,u in zip(STATES,p)})
            r["log_cross_count_"+c]=np.log1p(n)
            r["log_selected_"+c]=np.log1p(v["n_selected"])
        d.append(r)
    d=pd.DataFrame(d);assert len(d)==532*3 and d.groupby("edge").size().eq(3).all()
    results={}
    for name,df,kind in (("global_photo",d,"photo"),("north_photo",d[d.bbs_difference.notna()],"photo"),("north_bbs",d[d.bbs_difference.notna()],"bbs")):
        results[name]={label:model(df,kind,ctl,name=="global_photo")
                       for label,ctl in (("original_rich",fields),("compact",CONTEXT+CROSS))}
    ans={"method":"Posthoc matched-composition regression on unchanged observed crossing frame. Exclusive central majority states from <=3 sampled transects per status, no-crossing zero separate from missing. Pure state reporting requires >=10 pure boundaries and >=5 within-positive crossing varying blocks per status; full-state model variation gate; common weights proportional to minimum observed status prevalence on supported states, fixed across block omissions. Status coefficients conditioned on log crossing and sampled counts are model contrasts, not causal switches. Equal block-year weights, spatial delete-block t intervals. Prior outcome reused. No actual closure chronology.","original_measurement_sha256":SHA,
        "primary":"global_photo original_rich difference_standardized_minus_baseline","results":results}
    out.parent.mkdir(parents=True,exist_ok=True)
    out.write_text(json.dumps(ans,indent=2,allow_nan=False))
    slim={}
    for name,v in results.items():
        slim[name]={}
        for label,z in v.items():
            slim[name][label]={k:u for k,u in z.items() if k!="estimates"}
            if "estimates" in z:slim[name][label]["estimates"]={k:u for k,u in z["estimates"].items() if k.startswith("difference_")}
    print("CENTRE_STATE_RESULT "+json.dumps(slim,allow_nan=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("frame","measurement","out"):p.add_argument("--"+k,type=Path,required=True)
    with threadpool_limits(limits=1):run(**vars(p.parse_args()))
