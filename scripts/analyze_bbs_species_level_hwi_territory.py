"""Reproduce species-level conditional co-detection/HWI sensitivity (BBS).

python scripts/analyze_bbs_species_level_hwi_territory.py territory.csv avonet.csv
Use the exact input Git blobs in bbs_species_level_hwi_territory_results.json.
Uses archived route incidence, not raw native records. Different estimand from
community Jaccard; exploratory, with separate spatial/family delete-one analyses.
"""
import argparse
import hashlib
import json
from collections import defaultdict
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t
from threadpoolctl import threadpool_limits
from analyze_bbs_rail_validation import read, presence, key
from build_bbs_rail_validation import DOCS

RESULT=DOCS/"bbs_species_level_hwi_territory_results.json"
PREVIOUS=DOCS/"bbs_hwi_behavior_crosswalk_foraging_results.json"


def assert_blob(path,sha):
    raw=path.read_bytes()
    assert hashlib.sha1(f"blob {len(raw)}\0".encode()+raw).hexdigest()==sha


def run(territory_csv,avonet_csv):
    prior=json.loads(RESULT.read_text())
    for path,k in ((territory_csv,"territory"),(avonet_csv,"avonet")):
        assert_blob(path,prior["input_sha"][k])
    assert_blob(PREVIOUS,prior["input_sha"]["previous_crosswalk"])
    terr=pd.read_csv(territory_csv,encoding="utf-8-sig",usecols=["Species","Territory"])
    terr["Species"]=terr.Species.str.strip()
    terr=terr.set_index("Species",verify_integrity=True).Territory.to_dict()
    cw=dict(json.loads(PREVIOUS.read_text())["audit"]["crosswalk_territory"])
    av=pd.read_csv(avonet_csv,usecols=["Species1","Hand-Wing.Index","Mass","Range.Size",
                                      "Habitat.Density","Migration","Family1","Order1"])
    av=av.set_index("Species1",verify_integrity=True).rename(columns={
        "Hand-Wing.Index":"hwi","Mass":"mass","Range.Size":"range","Habitat.Density":"density",
        "Migration":"migration","Family1":"family","Order1":"order"})
    cells=read("bbs_cell_incidences.json.gz")["rows"]
    species={s:g for r in cells for g in ("low","high") for s in r[g]}
    detection={(tuple(r["cell"]),r["year"]):{
        s:p for v in presence(r).values() for s,p in v.items()} for r in cells}
    traits={}
    for s,g in species.items():
        a=av.loc[s].to_dict()
        assert (a["hwi"]<21)==(g=="low")
        v=terr.get(s,terr.get(cw.get(s)))
        if v in (1,2,3) and a["mass"]>0 and a["range"]>0 and a["density"] in (1,2,3) and a["migration"] in (1,2,3):
            traits[s]=dict(a,territory=v,g=g)
    assert len(traits)==376
    fields=prior["fields"]
    D=len(fields)
    groups=defaultdict(list)
    for r in read("bbs_landscape_frame.json.gz")["rows"]:
        edge,year=key(r["edge"]),r["year"]
        if not all((c,year) in detection for c in edge):continue
        a,b=(detection[c,year] for c in edge)
        x=np.array([r[k] for k in fields])
        block=tuple(r["block"])
        for s in (a.keys()|b.keys()) & traits.keys():
            p,q=a.get(s,0.),b.get(s,0.)
            u=p+q-p*q
            if u>0:groups[s,block,year].append((x,p*q/u,u,edge))
    by_species=defaultdict(list)
    for (s,block,year),rows in groups.items():
        if len(rows)<2:continue
        x=np.stack([r[0] for r in rows])
        y=np.array([r[1] for r in rows])
        w=np.array([r[2] for r in rows]);w/=w.sum()
        x=x-w@x;y=y-w@y
        xx=x.T@(w[:,None]*x);xy=x.T@(w*y)
        by_species[s].append((block,xx,xy,{r[3] for r in rows},len(rows)))
    eligible=[]
    for s,gs in by_species.items():
        a={g[0] for g in gs if g[1][0,0]>1e-10}
        b={g[0] for g in gs if g[1][1,1]>1e-10}
        edges=set().union(*(g[3] for g in gs))
        if len(a)>=2 and len(b)>=2 and len(edges)>=20:
            eligible.append((s,traits[s],gs))
    assert len(eligible)==168
    assert {s for s,_,_ in eligible}=={x["species"] for x in prior["eligible_species"]}
    assert sum(g[4] for _,_,gs in eligible for g in gs)==37368

    def features(a):
        h=(a["hwi"]-21)/10
        v=float(a["territory"]==3)
        return np.array([1,h,v,h*v,np.log10(a["mass"])-1.5,np.log10(a["range"])-6,
                         a["density"]==2,a["density"]==3,a["migration"]==2,a["migration"]==3])

    def fit_model(es,ids):
        P=D*len(ids)
        full=np.zeros((P,P)); rhs=np.zeros(P)
        bs=defaultdict(lambda:[np.zeros((P,P)),np.zeros(P)])
        fs=defaultdict(lambda:[np.zeros((P,P)),np.zeros(P)])
        for s,a,gs in es:
            z=features(a)[ids]; zz=np.outer(z,z)
            for block,xx,xy,_,_ in gs:
                A=np.kron(zz,xx)/len(gs)
                B=np.kron(z,xy)/len(gs)
                full+=A;rhs+=B
                bs[block][0]+=A;bs[block][1]+=B
                fs[a["family"]][0]+=A;fs[a["family"]][1]+=B
        def solve(A,b):
            scales=np.sqrt(np.diag(A))
            if (scales<1e-12).any():return None
            M=A/np.outer(scales,scales)
            if np.linalg.matrix_rank(M,tol=1e-9)<P:return None
            c=(np.linalg.solve(M,b/scales)/scales).reshape(-1,D)
            ret={prior["terms"][j]:float(c[i,0]-c[i,1]) for i,j in enumerate(ids)}
            if "HWI10_x_yearround" in ret:
                ret["HWI10_yearround"]=ret["HWI10"]+ret["HWI10_x_yearround"]
            return ret
        est=solve(full,rhs)
        if est is None:return {"status":"rank deficient"}
        def interval(k,groups):
            vals=[solve(full-A,rhs-b) for A,b in groups.values()]
            if len(vals)<3 or any(v is None for v in vals):return None
            x=np.array([v[k] for v in vals])
            se=np.sqrt((len(x)-1)*np.mean((x-x.mean())**2))
            v=est[k];d=t.ppf(.975,len(x)-1)*se
            return [v,v-d,v+d]
        return dict(species=len(es),parameters=P,blocks=len(bs),families=len(fs),
                    estimates={k:dict(estimate=v,block_interval=interval(k,bs),
                                      family_interval=interval(k,fs)) for k,v in est.items()})

    results={
        "HWI":fit_model(eligible,[0,1]),
        "HWI_territory":fit_model(eligible,[0,1,2,3]),
        "adjusted":fit_model(eligible,list(range(10))),
        "adjusted_passerines":fit_model([e for e in eligible if e[1]["order"]=="Passeriformes"],list(range(10)))}
    for name,r in results.items():
        assert r["species"]==prior["models"][name]["species"]
        for k,e in r["estimates"].items():
            expected=prior["models"][name]["estimates"][k]["estimate"]
            np.testing.assert_allclose(e["estimate"],expected,atol=1e-8,rtol=0)
    print(json.dumps(results,indent=2,allow_nan=False))

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("territory_csv",type=Path)
    p.add_argument("avonet_csv",type=Path)
    with threadpool_limits(limits=1):run(**vars(p.parse_args()))
