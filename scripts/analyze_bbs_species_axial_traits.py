"""Species-level axial distance-decay trait model, fixed 699-pair BBS frame.

No filtering by coefficient sign, no HWI bins in model. Conditional expected
co-detection given union, using route-incidence-derived probabilities.
Species x block x year weighted FE; species-equal weights across groups.
Covariate slopes all interact with the included traits.
"""
import argparse,json,math
from pathlib import Path
from collections import defaultdict,Counter
import numpy as np
import pandas as pd
from scipy.stats import t
from threadpoolctl import threadpool_limits
from analyze_hwi_centre_state_annual_bridge import load,FRAME_SHA,YEARS,CATS
from analyze_hwi_rail_axial_orientation import bbs_rows,DIST,ALIGN
from analyze_bbs_axial_decay_robustness import AXIAL_SHA,ENV,DA,MOD,ENV_DIFF,ENV_MOD,candidates,augment
from analyze_bbs_axial_trait_strata import check,AV,TERR,CROSSWALK,COUNT_BLOB
from analyze_bbs_rail_validation import read,presence
from build_bbs_rail_validation import DOCS

def traits(avonet,territory):
    check(avonet,AV);check(territory,TERR)
    p=DOCS/"bbs_hwi_behavior_crosswalk_foraging_results.json";check(p,CROSSWALK)
    cw=dict(json.loads(p.read_text())["audit"]["crosswalk_territory"])
    av=pd.read_csv(avonet,usecols=["Species1","Hand-Wing.Index","Habitat.Density","Migration","Mass","Range.Size","Family1","Order1"]).set_index("Species1",verify_integrity=True)
    terr=pd.read_csv(territory,encoding="utf-8-sig",usecols=["Species","Territory"])
    terr["Species"]=terr.Species.str.strip();terr=terr.set_index("Species",verify_integrity=True).Territory.to_dict()
    check(DOCS/"bbs_cell_incidences.json.gz",COUNT_BLOB)
    cells=read("bbs_cell_incidences.json.gz")["rows"]
    spp={s:g for r in cells for g in ("low","high") for s in r[g]}
    assert len(spp)==420
    tv={}
    for s,g in sorted(spp.items()):
        a=av.loc[s].to_dict()
        assert (a["Hand-Wing.Index"]<21)==(g=="low")
        code=terr.get(s,terr.get(cw.get(s)))
        if code not in (1,2,3):continue
        assert a["Mass"]>0 and a["Range.Size"]>0 and a["Habitat.Density"] in (1,2,3) and a["Migration"] in (1,2,3)
        h=(a["Hand-Wing.Index"]-21)/10;v=float(code==3)
        tv[s]={"family":a["Family1"],"order":a["Order1"],"guild":g,"territory":int(code),
              "density":int(a["Habitat.Density"]),"migration":int(a["Migration"]),
              "z":np.array([1.,h,v,h*v,float(a["Habitat.Density"]==2),float(a["Habitat.Density"]==3),
                 float(a["Migration"]==2),float(a["Migration"]==3),math.log10(a["Mass"])-1.5,
                 math.log10(a["Range.Size"])-6,h*float(a["Habitat.Density"]==2),h*float(a["Habitat.Density"]==3)])}
    assert len(tv)==376
    det={(tuple(r["cell"]),r["year"]):{s:p for x in presence(r).values() for s,p in x.items()} for r in cells}
    return tv,det

NAMES=("intercept","HWI10","yearround","HWI10_x_yearround","semiopen","open","partial_migrant","migrant","log_mass","log_range","HWI10_x_semiopen","HWI10_x_open")
def grouped(rows,fields,tv,det):
    d=defaultdict(list)
    for r in rows:
        x=np.array([r[f] for f in fields])
        a,b=(det[r[k],r["year"]] for k in ("a","b"))
        for s in (a.keys()|b.keys()) & tv.keys():
            p,q=a.get(s,0.),b.get(s,0.)
            u=p+q-p*q
            if u>0:d[s,r["block"],r["year"]].append((x,p*q/u,u,(r["a"],r["b"])))
    by=defaultdict(list)
    for (s,b,y),rr in d.items():
        if len(rr)<2:continue
        X=np.stack([v[0] for v in rr]);Y=np.array([v[1] for v in rr]);w=np.array([v[2] for v in rr]);w/=w.sum()
        X-=w@X;Y-=w@Y
        xx=X.T@(w[:,None]*X);xy=X.T@(w*Y)
        by[s].append((b,xx,xy,{v[3] for v in rr},len(rr)))
    return by

def model(es,fields,ids):
    D=len(fields);P=D*len(ids)
    A=np.zeros((P,P));B=np.zeros(P)
    bs=defaultdict(lambda:[np.zeros((P,P)),np.zeros(P)])
    fs=defaultdict(lambda:[np.zeros((P,P)),np.zeros(P)])
    for s,a,gs in es:
        z=a["z"][ids];zz=np.outer(z,z)
        for b,xx,xy,_,_ in gs:
            aa=np.kron(zz,xx)/len(gs);bb=np.kron(z,xy)/len(gs)
            A+=aa;B+=bb
            bs[b][0]+=aa;bs[b][1]+=bb
            fs[a["family"]][0]+=aa;fs[a["family"]][1]+=bb
    def solve(A,B):
        scale=np.sqrt(np.maximum(np.diag(A),0))
        if np.min(scale)<1e-12:return None
        M=A/np.outer(scale,scale)
        if np.linalg.matrix_rank(M,tol=1e-9)<P:return None
        v=(np.linalg.solve(M,B/scale)/scale).reshape(len(ids),D)
        ret={}
        for j,i in enumerate(ids):
            for k,w in (("distance",{"log_dist":math.log(2)}),
                        ("active_decay",{DA[0]:math.log(2)}),("inactive_decay",{DA[1]:math.log(2)}),
                        ("status_decay_difference",{DA[0]:math.log(2),DA[1]:-math.log(2)})):
                ret[NAMES[i]+"__"+k]=float(v[j]@np.array([w.get(f,0.) for f in fields]))
        return ret
    full=solve(A,B)
    out={"species":len(es),"families":len(fs),"blocks":len(bs),"parameters":P}
    if full is None:return dict(out,status="rank deficient")
    deletions={k:[solve(A-a,B-b) for a,b in g.values()] for k,g in (("block",bs),("family",fs))}
    def interval(v,rows,k):
        if len(rows)<8 or any(r is None for r in rows):return None
        x=np.array([r[k] for r in rows]);se=np.sqrt((len(x)-1)*np.mean((x-x.mean())**2))
        h=t.ppf(.975,len(x)-1)*se
        return [float(v-h),float(v+h)]
    out["estimates"]={k:{"estimate":v,**{label+"_interval95":interval(v,rr,k) for label,rr in deletions.items()}} for k,v in full.items()}
    out["estimable_deletions"]={k:sum(r is not None for r in rr) for k,rr in deletions.items()}
    return out

def run(frame,axial,avonet,territory,out):
    f=load(frame,FRAME_SHA,"frozen_hwi_537_frame.json")
    g=load(axial,AXIAL_SHA,"rail_axial_orientation.json")
    assert g["frame_sha256"]==FRAME_SHA and g["cells"]==498
    lookup={tuple(r["cell"]):r["status"] for r in g["rows"]}
    env={k:candidates(f["years"][YEARS[0]],k)[0] for k in ENV}
    rows=augment(bbs_rows(lookup),lookup,env)
    assert len(rows)==699*3 and all(r["env_complete"] for r in rows)
    assert all(r["avail_active_normal"]==r["avail_inactive_normal"]==1 for r in rows)
    fields=DIST+ALIGN+DA+tuple(k for k in MOD if k!="dist_avail_inactive_normal")+ENV_DIFF+ENV_MOD
    tv,det=traits(avonet,territory)
    by=grouped(rows,fields,tv,det)
    es=[]
    # Freeze a minimum of 40 distinct pairs, 3 independent geographic blocks
    # with within-species variation in distance and each status decay term.
    for s,gs in sorted(by.items()):
        pairs=set().union(*(v[3] for v in gs))
        bcounts={f:len({v[0] for v in gs if v[1][fields.index(f),fields.index(f)]>1e-10})
                 for f in ("log_dist",*DA)}
        if len(pairs)>=40 and min(bcounts.values())>=3:
            es.append((s,tv[s],gs))
    qa={"matched_species":len(tv),"eligible_species":len(es),
        "families":len({a["family"] for _,a,_ in es}),"orders":len({a["order"] for _,a,_ in es}),
        "species_pair_year_rows":sum(r[4] for _,_,gs in es for r in gs),
        "guilds":dict(Counter(a["guild"] for _,a,_ in es)),
        "density_by_guild":{g:dict(Counter(str(a["density"]) for _,a,_ in es if a["guild"]==g)) for g in ("low","high")},
        "territory_by_guild":{g:dict(Counter(str(a["territory"]) for _,a,_ in es if a["guild"]==g)) for g in ("low","high")}}
    ans={"method":"Continuous HWI per 10 units, expected conditional shared species probability pA*pB/(pA+pB-pA*pB), union-weighted within species-block-year and equal species total weight. Original 699 pairs, 156 cells, 3 years. All geography slopes interact with all included traits. Species x block x year FE (not species x endpoint FE); no species absence inference. Separate block and family deletions, not joint. Eligibility 40 distinct pairs and >=3 varying blocks for each distance and status direction interaction; no outcome-driven threshold changes. Exploratory, different estimand from pooled Jaccard.","support":qa,"fields":list(fields),"trait_names":NAMES,"results":{}}
    if len(es)>=50 and qa["families"]>=15 and min(qa["guilds"].values())>=10:
        ans["results"]["HWI"]=model(es,fields,[0,1])
        ans["results"]["adjusted"]=model(es,fields,list(range(10)))
        ans["results"]["habitat_interaction"]=model(es,fields,list(range(12)))
        ps=[v for v in es if v[1]["order"]=="Passeriformes"]
        if len(ps)>=50 and len({a["family"] for _,a,_ in ps})>=15:
            ans["results"]["passerines_adjusted"]=model(ps,fields,list(range(10)))
    else:ans["status"]="insufficient species/family support"
    out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(ans,indent=2,allow_nan=False))
    slim=dict(ans);slim["results"]={k:{**{a:b for a,b in v.items() if a!="estimates"},"estimates":{a:b for a,b in v.get("estimates",{}).items() if a.endswith("__status_decay_difference") or a.startswith("HWI10__")}} for k,v in ans["results"].items()}
    print("SPECIES_AXIAL_RESULT "+json.dumps(slim,allow_nan=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("frame","axial","avonet","territory","out"):p.add_argument("--"+k,type=Path,required=True)
    with threadpool_limits(limits=1):run(**vars(p.parse_args()))
