"""Test topology beyond crossing presence and rail amount on frozen HWI frame.
Archived component reach: max over crossing components of min endpoint km.
Fraction of shorter endpoint total length is normalized reach, NOT graph
centrality, actual travel distance, or measured habitat continuity.
"""
import argparse, json, hashlib, zipfile
from pathlib import Path
from collections import Counter,defaultdict
import numpy as np
from threadpoolctl import threadpool_limits
from analyze_hwi_centre_state_annual_bridge import fit,summ,key,load,FRAME_SHA,YEARS,CATS,CROSS
from analyze_hwi_crossing_habitat_prediction import train_predict

REACH_SHA="2cfa675e1a5038d369210ff7d12563e09ddfa0f471394e16c73e9e28cc908f98"
STATUS_SHA="7338892461cac193d17460cdefd905de007c63384d49d16ce832c55f3631c3c0"
COUNT=tuple("count_"+c for c in CATS)
REACH=tuple("reach_"+c for c in CATS)
FRACTION=tuple("fraction_"+c for c in CATS)
def predict(rows,designs):
    names=list(designs)
    groups=sorted({(r["continent"],r["block"]) for r in rows[YEARS[0]]})
    keys=[key(r) for r in rows[YEARS[0]]]
    g=[(r["continent"],r["block"]) for r in rows[YEARS[0]]]
    assert all([key(r) for r in rows[y]]==keys for y in YEARS)
    data={n:np.array([[[r[k] for k in f] for r in rows[y]] for y in YEARS]) for n,f in designs.items()}
    y=np.array([[r["y"] for r in rows[t]] for t in YEARS])
    result={}
    for scheme,train,test in (("spatial",[0,1,2],[0,1,2]),("forward",[0,1],[2]),("continent",[0,1,2],[0,1,2])):
        labs=g if scheme!="continent" else [x[0] for x in g]
        folds=sorted(set(labs));loss={n:np.full(len(keys),np.nan) for n in names}
        for fold in folds:
            a=np.array([i for i,x in enumerate(labs) if x!=fold])
            b=np.array([i for i,x in enumerate(labs) if x==fold])
            gg=[g[i] for i in a]
            assert not set(gg)&{g[i] for i in b}
            assert len(a)>=100 and len(set(gg))>=20
            for n in names:
                A=data[n][train].mean(axis=0);B=data[n][test].mean(axis=0)
                p=train_predict(A[a],y[train].mean(axis=0)[a],B[b],gg)
                loss[n][b]=(p-y[test].mean(axis=0)[b])**2
        assert all(np.isfinite(x).all() for x in loss.values())
        v={n:np.array([np.mean(x[[i for i,b in enumerate(g) if b==k]]) for k in groups]) for n,x in loss.items()}
        rng=np.random.default_rng(20261204);ix=rng.integers(0,len(groups),size=(3999,len(groups)))
        changes={}
        for a,b in (("base","count"),("base","reach"),("base","fraction"),("count","count_reach"),("count","count_fraction")):
            d=v[a]-v[b]
            changes[a+"_to_"+b]={"delta_mse":float(d.mean()),"relative_improvement":float(d.mean()/v[a].mean()),"interval95_delta":np.quantile(d[ix].mean(axis=1),[.025,.975]).tolist()}
        result[scheme]={"mse":{k:float(x.mean()) for k,x in v.items()},"changes":changes}
    return result

def run(frame,reach,status,out):
    f=load(frame,FRAME_SHA,"frozen_hwi_537_frame.json")
    n=load(reach,REACH_SHA,"rail_component_reach.json")
    s=load(status,STATUS_SHA,"world_rail_km_by_status_100km_200km.json")
    assert n["exact_crossing_and_grid_km_replay"] and n["n_candidate_edges"]==1645
    assert n["source_release"]==s["source_Overture_release"]
    net={key(r):r for r in n["edges"]}
    assert len(net)==n["n_supported_edges"]
    km={c:{(r["source_equal_area_grid_ix"],r["source_equal_area_grid_iy"]):r["km"] for r in s["grids_km_by_category_and_width"][c]["200000"]} for c in CATS}
    raw={}
    for y in YEARS:
        a=[]
        for r in f["years"][y]:
            k=key(r)
            if k not in net:continue
            z=dict(r,a=k[0],b=k[1],block=tuple(r["block"]),y=-r["difference_jaccard"])
            for c in CATS:
                q=net[k][c];count=q["crossings"];L=q["reach_km"]
                assert bool(count)==bool(r["cross_"+c])
                total=min(km[c].get(k[0],0.),km[c].get(k[1],0.))
                assert 0<=L<=total+.001
                if count:assert L>0 and total>0
                z["count_"+c]=np.log1p(count)
                z["reach_"+c]=np.log1p(L)
                z["fraction_"+c]=min(1,L/total) if count else 0.
            a.append(z)
        raw[y]=sorted(a,key=key)
    assert len(raw[YEARS[0]])>=100
    assert all(len(raw[y])==len(raw[YEARS[0]]) for y in YEARS)
    a=raw[YEARS[0]]
    scales={};qa={}
    for label,fs in (("reach",REACH),("fraction",FRACTION)):
        positive=[[r[k] for r in a if r["cross_"+c]] for k,c in zip(fs,CATS)]
        pooled=np.concatenate(positive);q=np.quantile(pooled,[.25,.5,.75]);iqr=q[2]-q[0]
        assert iqr>0
        # Reference median must be within both observed ranges.
        assert all(min(x)<=q[1]<=max(x) for x in positive)
        scales[label]={"quartiles":q.tolist(),"status_quantiles":[np.quantile(x,[0,.25,.5,.75,1]).tolist() for x in positive]}
        qa[label]={}
        for k,c in zip(fs,CATS):
            by=defaultdict(list)
            for r in a:
                if r["cross_"+c]:by[(r["continent"],r["block"])].append(r[k])
            qa[label][c]={"positive_edges":sum(map(len,by.values())),"within_positive_varying_blocks":int(sum(max(v)-min(v)>1e-8 for v in by.values()))}
            for y in YEARS:
                for r in raw[y]:r[k]=(r[k]-q[1])/iqr if r["cross_"+c] else 0.
    counts={c:sum(r["cross_"+c]>0 for r in a) for c in CATS}
    block_count=len({(r["continent"],r["block"]) for r in a})
    F=tuple(f["model_fields"])
    c={CROSS[0]:1.,CROSS[1]:-1.}
    designs={"base":F,"count":F+COUNT,"reach":F+REACH,"fraction":F+FRACTION,"count_reach":F+COUNT+REACH,"count_fraction":F+COUNT+FRACTION}
    ans={"method":"Exact component reach and original cell lengths from authenticated archives; normalized reach = maximal component reach / min total same-status endpoint length. Zero for absent direct crossing, missing graph excluded. Reach and fraction centered on pooled positive median and scaled by pooled IQR; zero absent separate from present. Original annual estimator, equal-block weights, block-score covariance. Held-out fixed ridge with same block weights, no tuning, 3 prediction schemes. Posthoc no direct movement or causal evidence.","boundaries":len(a),"blocks":block_count,"positive_crossings":counts,"support":qa,"scales":scales,"associations":{}}
    for name,fs in designs.items():
        weights={"status_contrast":c}
        for label,ks in (("reach",REACH),("fraction",FRACTION),("count",COUNT)):
            if not all(k in fs for k in ks):continue
            weights[label+"_active"]={ks[0]:1.}
            weights[label+"_inactive"]={ks[1]:1.}
            weights[label+"_difference"]={ks[0]:1.,ks[1]:-1.}
        z={}
        for label,w in weights.items():
            try:
                runs=[fit(raw[y],fs,w) for y in YEARS]
                v=np.array([x[0] for x in runs]);scores=np.stack([x[1] for x in runs])
                assert all(x[2]==runs[0][2] for x in runs)
                z[label]=summ(v,scores,runs[0][2])
            except (AssertionError,np.linalg.LinAlgError) as e:
                z[label]={"status":"rank or support failure","reason":str(e)}
        ans["associations"][name]=z
    if min(x["within_positive_varying_blocks"] for q in qa.values() for x in q.values())>=10:
        ans["prediction"]=predict(raw,designs)
    else:ans["prediction"]={"status":"insufficient within-positive topology variation"}
    out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(ans,indent=2,allow_nan=False))
    slim=dict(ans);slim["associations"]={n:{k:{a:v[a] for a in ("estimate","interval95") if a in v} or v for k,v in z.items()} for n,z in ans["associations"].items()}
    print("NETWORK_RESULT "+json.dumps(slim,allow_nan=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("frame","reach","status","out"):p.add_argument("--"+k,type=Path,required=True)
    with threadpool_limits(limits=1):run(**vars(p.parse_args()))
