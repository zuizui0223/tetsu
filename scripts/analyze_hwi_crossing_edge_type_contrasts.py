"""Association diagnostic: which mapped crossing-edge type covaries with HWI contrast?

Reuses frozen 532/537 WorldCover crossing data; not a new prediction test.
Natural = forest adjacent to shrub/grass/bare. Dependent = requires crop/built
in opening definition, not direct proof of artificial structure or traffic.
"""
import argparse
import json
from pathlib import Path
from collections import defaultdict
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from analyze_hwi_crossing_habitat_prediction import prepare, read_zip, FRAME_SHA
from analyze_hwi_earthenv_spatial_configuration import build_frame
from analyze_hwi_landscape_mixing import panel, support
from build_bbs_rail_validation import CONTEXT, CROSS

MEASURE_SHA="91e0cc684b16f6cfa23a8fc31ea1ef5845fed44e748fc06c84e316e740849c18"
CATS=("active_normal","inactive_normal")
NAT=["natural_edge_"+c for c in CATS]
DEP=["dependent_edge_"+c for c in CATS]
TERMS=[NAT[0],DEP[0],NAT[1],DEP[1]]
SCALE=.25

def run(frame,measurement,out):
    f=read_zip(frame,FRAME_SHA,"frozen_hwi_537_frame.json")
    g=read_zip(measurement,MEASURE_SHA,"hwi_point_scoped_crossing_edge.json")
    rows,models,qa=prepare(f,g)
    assert qa["boundaries"]==532 and qa["active_varying_blocks"]==27
    # Reconstruct the boundary identity independently rather than rely on order.
    geo=build_frame()
    original={tuple(sorted((tuple(r["a"]),tuple(r["b"])))):r for r in g["rows"]}
    rich={int(y):{tuple(sorted((tuple(r["a"]),tuple(r["b"])))):r for r in f["years"][y]}
          for y in ("2023","2024","2025")}
    fields=list(f["model_fields"])
    extra_context=[q+"_"+c for c in CATS for q in ("log_cross_count","forest","open","built","log_selected")]
    records=[]
    for r in geo.to_dict("records"):
        key=r["edge"];m=original[key]["status"]
        if not all(v.get("complete_raster",False) for v in (m[c] for c in CATS)):continue
        z=rich[r["year"]][key]
        assert abs(r["photo_difference"]+z["difference_jaccard"])<1e-10
        r.update({k:float(z[k]) for k in fields})
        for c in CATS:
            v=m[c];n=v["n_crossing"];s=v["n_selected"]
            if not n:
                assert v["measurement"] is None and s==0
                forest=opening=built=natural=dependent=0.
            else:
                a,b=(v["measurement"][k] for k in ("all_open","natural_open"))
                forest,opening,built,natural,dependent=a["forest_available"],a["open_center"],a["built_center"],b["any_edge"],a["any_edge"]-b["any_edge"]
                assert -1e-10<=natural<=1 and -1e-10<=dependent<=1
            r.update({"log_cross_count_"+c:np.log1p(n),"log_selected_"+c:np.log1p(s),
                      "forest_"+c:forest,"open_"+c:opening,"built_"+c:built,
                      "natural_edge_"+c:natural,"dependent_edge_"+c:dependent})
        records.append(r)
    d=pd.DataFrame(records)
    assert len(d)==532*3 and d.groupby("edge").size().eq(3).all()
    result={}
    for name,df,kind in (("global_photo",d,"photo"),("north_photo",d[d.bbs_difference.notna()],"photo"),("north_bbs",d[d.bbs_difference.notna()],"bbs")):
        result[name]={}
        s=df[df.year.eq(2023)]
        q=support(df)
        variation={}
        for c in CATS:
            p=s[s["cross_"+c]>0]
            for k in ("natural_edge_","dependent_edge_"):
                term=k+c
                variation[term]={"positive_crossings":len(p),"nonzero":int((p[term]>1e-10).sum()),
                     "varying_blocks":int((p.groupby("block")[term].agg(lambda a:a.max()-a.min())>1e-10).sum())}
        result[name]["support"]=q
        result[name]["within_positive_crossing_support"]=variation
        # Do not fit a contrast with zero observed within-status variation.
        # Global must have >=20 active-varying crossing blocks; each edge term
        # must vary within positive crossings in >=5 blocks. BBS exploratory gate.
        if (q["pairs"]<30 or q["informative_blocks"]<5 or
            min(q["varying_crossing_blocks"])<(20 if name=="global_photo" else 2) or
            min(x["varying_blocks"] for x in variation.values())<5):
            result[name]["status"]="insufficient support";continue
        targets=[kind+"_"+k for k in ("difference","low","high")]
        def transform(m):
            r={}
            for j,k in enumerate(("difference","low","high")):
                a,b,c,e=m[:,j]*SCALE
                r.update({k+"_active_natural":a,k+"_active_dependent":b,
                          k+"_inactive_natural":c,k+"_inactive_dependent":e,
                          k+"_active_type_difference":b-a,
                          k+"_inactive_type_difference":e-c,
                          k+"_status_by_type":(b-a)-(e-c)})
            return r
        for label,base in (("compact",CONTEXT+CROSS),("original_rich",fields)):
            for mode,ctl in (("status_and_flanks",base+["log_cross_count_"+c for c in CATS]+["forest_"+c for c in CATS]+["log_selected_"+c for c in CATS]),
                             ("full_context",base+extra_context)):
                ctl=list(dict.fromkeys(ctl))
                result[name][label+"_"+mode]=panel(df,ctl,TERMS,targets,transform)
    out.parent.mkdir(parents=True,exist_ok=True)
    ans=dict(method="Posthoc explanatory contrast; same measured crossing data and photo outcome as failed prior prediction. 0.25 difference in sampled edge-type prevalence; zero exposure at absent crossings; missing positive crossings excluded. Region-year FE, equal region-year weights, spatial delete-one intervals. Natural/dependent contrast is conditional on crossing indicators and context, not causal, not independent replication. Full context additionally adjusts open and built fractions; rank/support enforced.",
        frame_sha256=FRAME_SHA,measurement_sha256=MEASURE_SHA,primary_diagnostic="global_photo compact_full_context difference_active_type_difference",results=result)
    out.write_text(json.dumps(ans,indent=2,allow_nan=False))
    slim={}
    for name,v in result.items():
        slim[name]={k:x for k,x in v.items() if k in ("support","within_positive_crossing_support","status")}
        for k,x in v.items():
            if not isinstance(x,dict) or "estimates" not in x:continue
            slim[name][k]={a:b for a,b in x["estimates"].items() if a.startswith("difference_")}
    print(json.dumps(slim,allow_nan=False),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("frame","measurement","out"):p.add_argument("--"+k,type=Path,required=True)
    with threadpool_limits(limits=1):run(**vars(p.parse_args()))
