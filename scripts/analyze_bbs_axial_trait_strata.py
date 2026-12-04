"""Habitat- and territoriality-stratified axial distance decay on fixed BBS cells.

Prespecified comparative targets: semi-open vs dense and year-round vs other
territoriality, on exactly common pair-year support. Open vs other strata and
migration are secondary. No new sampling, no inferred edge affinity.
"""
import argparse,json,hashlib,math
from pathlib import Path
from collections import Counter,defaultdict
import numpy as np
import pandas as pd
from scipy.stats import t
from threadpoolctl import threadpool_limits
from analyze_hwi_centre_state_annual_bridge import load,FRAME_SHA,YEARS,CATS,key,summ
from analyze_hwi_rail_axial_orientation import bbs_rows,endpoint_fit,DIST,ALIGN
from analyze_bbs_axial_decay_robustness import AXIAL_SHA,ENV,DA,MOD,ENV_DIFF,ENV_MOD,candidates,exact_gap,augment
from analyze_bbs_rail_validation import read,presence,similarity
from build_bbs_rail_validation import DOCS

AV="e210b459a740800551a6b4fa2f79c48f4ab98018"
TERR="e27505c3e9593d0533d1284a6a552206d0234beb"
CROSSWALK="ff3ced9cf46e34d3b0de4f97a76e9e1ac56c086e"
COUNT_BLOB="594ee2382a9c5602f88530680cb24781525a1ce5"
def check(p,sha):
    b=p.read_bytes()
    assert hashlib.sha1(f"blob {len(b)}\0".encode()+b).hexdigest()==sha,(str(p),sha)
def masks(avonet,territory):
    check(avonet,AV);check(territory,TERR)
    cw_path=DOCS/"bbs_hwi_behavior_crosswalk_foraging_results.json"
    check(cw_path,CROSSWALK)
    cw=dict(json.loads(cw_path.read_text())["audit"]["crosswalk_territory"])
    av=pd.read_csv(avonet,usecols=["Species1","Hand-Wing.Index","Habitat.Density","Migration","Habitat"]).set_index("Species1",verify_integrity=True)
    terr=pd.read_csv(territory,encoding="utf-8-sig",usecols=["Species","Territory"])
    terr["Species"]=terr.Species.str.strip()
    terr=terr.set_index("Species",verify_integrity=True).Territory.to_dict()
    check(DOCS/"bbs_cell_incidences.json.gz",COUNT_BLOB)
    cells=read("bbs_cell_incidences.json.gz")["rows"]
    species={s:g for r in cells for g in ("low","high") for s in r[g]}
    assert len(species)==420
    av=av.loc[sorted(species)]
    assert all((av.at[s,"Hand-Wing.Index"]<21)==(g=="low") for s,g in species.items())
    assert av[["Habitat.Density","Migration"]].isin([1,2,3]).all().all()
    tm={s:terr.get(s,terr.get(cw.get(s))) for s in species}
    tm={s:v for s,v in tm.items() if v in (1,2,3)}
    assert len(tm)==376
    m={"all":set(species),"territory_matched":set(tm),
       "yearround":{s for s,v in tm.items() if v==3},
       "other_territory":{s for s,v in tm.items() if v<3}}
    for label,col in (("density","Habitat.Density"),("migration","Migration")):
        for v in (1,2,3):m[label+str(v)]=set(av.index[av[col].eq(v)])
    audit={k:{g:sum(species[s]==g for s in v) for g in ("low","high")} for k,v in m.items()}
    det={(tuple(r["cell"]),r["year"]):presence(r) for r in cells}
    return m,audit,det

def sim(r,det,mask,g,minimum):
    a,b=[{s:p for s,p in det[r[k],r["year"]][g].items() if s in mask} for k in ("a","b")]
    if min(len(a),len(b))<minimum:return None
    return similarity(a,b)

def make_rows(rows,m,det):
    for r in rows:
        for k,v in m.items():
            x,y=[sim(r,det,v,g,0 if k=="all" else 2) for g in ("low","high")]
            r[k]=x-y if x is not None and y is not None else None
        assert abs(r["all"]-r["difference"])<1e-12
    return rows

def common(rows,fields):
    by=defaultdict(list)
    for r in rows:by[r["a"],r["b"]].append(r)
    assert all(len(v)==3 for v in by.values())
    return [r for v in by.values() if all(r[k] is not None for r in v for k in fields) for r in v]

def fit_targets(rows,fields,targets):
    n=len(rows)//3;blocks=len({r["block"] for r in rows})
    ans={"pairs":n,"blocks":blocks}
    if n<100 or blocks<8:
        return dict(ans,status="insufficient common pairs or blocks")
    contrasts={"distance_per_doubling":{"log_dist":math.log(2)},
      "active_decay":{"dist_align_"+CATS[0]:math.log(2)},
      "inactive_decay":{"dist_align_"+CATS[1]:math.log(2)},
      "status_decay_difference":{"dist_align_"+CATS[0]:math.log(2),"dist_align_"+CATS[1]:-math.log(2)}}
    ans["effects"]={}
    for target in targets:
        rr=[endpoint_fit([r for r in rows if r["year"]==int(y)],fields,target) for y in YEARS]
        if any(v is None for v in rr):
            ans["effects"][target]={"status":"rank deficient"};continue
        keys=rr[0][2];assert all(r[2]==keys for r in rr)
        z={}
        for term,w in contrasts.items():
            c=np.array([w.get(f,0.) for f in fields])
            v=np.array([c@r[0] for r in rr]);sc=np.stack([r[1]@c for r in rr])
            lev=[]
            for r in rr:
                q=c/r[5];u=r[4]@q
                p=np.einsum("i,bij,j->b",u,r[3],u)/float(q@u)
                assert abs(p.sum()-1)<1e-8
                lev.append([int((p>1e-8).sum()),float(1/(p@p))])
            if min(x[0] for x in lev)<8:
                z[term]={"status":"insufficient contrast information","information":lev};continue
            s=summ(v,sc,keys)
            h=t.ppf(.975,len(keys)-1)*s["se"]
            z[term]={"estimate":s["estimate"],"interval95":[s["estimate"]-h,s["estimate"]+h],"annual":s["annual"],"information":lev}
            if term=="status_decay_difference" and target.startswith("paired_"):
                loo=[]
                for k in keys:
                    ss=[endpoint_fit([r for r in rows if r["year"]==int(y) and r["block"]!=k],fields,target) for y in YEARS]
                    if all(v is not None for v in ss):loo.append(float(np.mean([c@v[0] for v in ss])))
                z[term]["delete_block"]={"estimable":len(loo),"positive":sum(v>0 for v in loo),"range":[min(loo),max(loo)] if loo else None}
        ans["effects"][target]=z
    return ans

def run(frame,axial,avonet,territory,out):
    f=load(frame,FRAME_SHA,"frozen_hwi_537_frame.json")
    g=load(axial,AXIAL_SHA,"rail_axial_orientation.json")
    assert g["cells"]==498 and g["frame_sha256"]==FRAME_SHA
    lookup={tuple(r["cell"]):r["status"] for r in g["rows"]}
    env={k:candidates(f["years"][YEARS[0]],k)[0] for k in ENV}
    rows=augment(bbs_rows(lookup),lookup,env)
    assert len(rows)==699*3 and all(r["env_complete"] for r in rows)
    m,audit,det=masks(avonet,territory)
    rows=make_rows(rows,m,det)
    assert all(r["avail_active_normal"]==r["avail_inactive_normal"]==1 for r in rows)
    fields=DIST+ALIGN+DA+tuple(k for k in MOD if k!="dist_avail_inactive_normal")+ENV_DIFF+ENV_MOD
    base=fit_targets(rows,fields,["all"])
    assert abs(base["effects"]["all"]["status_decay_difference"]["estimate"]-.07199465157749563)<1e-10
    result={"baseline":base,"strata":{},"paired":{}}
    for k in m:
        if k=="all":continue
        rr=common(rows,[k])
        result["strata"][k]=fit_targets(rr,fields,["all",k])
    # Direct paired contrasts. Use precisely the same design matrix for both
    # outcomes; the response difference gives its full paired covariance.
    for a,b in (("density2","density1"),("density2","density3"),
                ("yearround","other_territory"),("migration1","migration3")):
        rr=common(rows,[a,b])
        tag="paired_"+a+"_minus_"+b
        for r in rr:r[tag]=r[a]-r[b]
        result["paired"][tag]=fit_targets(rr,fields,["all",a,b,tag])
    for tag,groups,reference in (("density",["density1","density2","density3"],"all"),
          ("territory",["yearround","other_territory"],"territory_matched"),
          ("migration",["migration1","migration2","migration3"],"all")):
        rr=common(rows,[*groups,reference]);target="standardized_"+tag;delta="paired_"+target+"_minus_"+reference
        for r in rr:
            r[target]=float(np.mean([r[x] for x in groups]));r[delta]=r[target]-r[reference]
        result["paired"][target]=fit_targets(rr,fields,["all",reference,target,delta])
    ans={"method":"Fixed 699 BBS pairs, same environmental-adjusted endpoint FE distance design, archived route incidences. Species-weighted expected Jaccard conditional on two sampled distinct routes; >=2 detected species each guild/side/stratum in every year; minimum 100 pairs, 8 spatial blocks and 8 contrast-information blocks; pairwise comparisons on identical support. Density categories 1 dense, 2 semi-open, 3 open, not measured edge preference. Territory 3 year-round, 1/2 other. Equal mean of within-stratum Jaccard differences is descriptive standardization, not mediation. Small-block t intervals on annual covariance; posthoc multiple comparisons, no causal claims.",
        "trait_counts":audit,"fields":list(fields),"results":result}
    out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(ans,indent=2,allow_nan=False))
    def slim(z):
        a={k:v for k,v in z.items() if k!="effects"}
        if "effects" in z:a["effects"]={k:{n:x for n,x in v.items() if n in ("distance_per_doubling","active_decay","inactive_decay","status_decay_difference","status")} for k,v in z["effects"].items()}
        return a
    # Log only estimates relevant to the main contrast and support.
    compact={k:v for k,v in ans.items() if k!="results"}
    def trim(z):
        q={k:v for k,v in z.items() if k!="effects"}
        if "effects" in z:q["effects"]={k:v.get("status_decay_difference",v) for k,v in z["effects"].items()}
        return q
    compact["results"]={"baseline":trim(result["baseline"]),
       "strata":{k:trim(v) for k,v in result["strata"].items()},
       "paired":{k:trim(v) for k,v in result["paired"].items()}}
    print("TRAIT_AXIAL_RESULT "+json.dumps(compact,allow_nan=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("frame","axial","avonet","territory","out"):p.add_argument("--"+k,type=Path,required=True)
    with threadpool_limits(limits=1):run(**vars(p.parse_args()))
