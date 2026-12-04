"""Bridge the centre-state models to the original annual HWI estimator.

Fixed 537 -> 532 frame, same annual weighting, clustered score covariance.
Separate count adjustment from state standardization. No outcome selection.
"""
import argparse, json, hashlib, zipfile
from pathlib import Path
from collections import defaultdict
import numpy as np
from threadpoolctl import threadpool_limits
from analyze_world_railstatus_direct_boundary_beta import block_weights

FRAME_SHA="808f304ca21276b6c0f76d8ee4ed802d68a7b2088f7e099c8ff72e0f5f5b5f6f"
STATE_SHA="b35b840d28622c0c3e4c0104d69614647c6cdc5c92dfe1edacc79f4beda4084e"
ORIGINAL_MEASURE_SHA="91e0cc684b16f6cfa23a8fc31ea1ef5845fed44e748fc06c84e316e740849c18"
YEARS=("2023","2024","2025")
CATS=("active_normal","inactive_normal")
STATES=("built","natural_open","tree","other")
CROSS=tuple("cross_"+c for c in CATS)
COUNT=tuple(k+"_"+c for c in CATS for k in ("log_cross_count","log_selected"))
STATE=tuple(c+"_"+s for c in CATS for s in STATES[:3])
def load(p,digest,member):
    assert hashlib.sha256(p.read_bytes()).hexdigest()==digest
    with zipfile.ZipFile(p) as z:
        n=[n for n in z.namelist() if n.rsplit("/",1)[-1]==member]
        assert len(n)==1
        return json.loads(z.read(n[0]))
def key(r):return tuple(sorted((tuple(r["a"]),tuple(r["b"]))))
def fit(rows,fields,weights):
    blocks=defaultdict(list)
    for i,r in enumerate(rows):blocks[r["continent"],r["block"]].append(i)
    keys=sorted(blocks)
    w=block_weights(rows)
    X=np.array([[r[k] for k in fields]+[r["y"]] for r in rows],float)
    assert np.isfinite(X).all()
    for ix in blocks.values():X[ix]-=np.average(X[ix],axis=0,weights=w[ix])
    X*=np.sqrt(w)[:,None]
    A,y=X[:,:-1],X[:,-1]
    norm=np.sqrt(np.sum(A*A,axis=0))
    orig=np.sqrt(np.sum(w[:,None]*np.array([[r[k] for k in fields] for r in rows],float)**2,axis=0))
    keep=norm>np.maximum(1e-9,orig*1e-8)
    names=[f for f,k in zip(fields,keep) if k]
    assert all(k in names for k in weights)
    Z=A[:,keep]/norm[keep]
    singular=np.linalg.svd(Z,compute_uv=False)
    assert singular[-1]>=1e-8*singular[0],"rank gate"
    g=np.array([Z[blocks[k]].T@Z[blocks[k]] for k in keys])
    h=np.array([Z[blocks[k]].T@y[blocks[k]] for k in keys])
    inv=np.linalg.inv(g.sum(axis=0));b=inv@h.sum(axis=0)
    scores=(h-np.einsum("bij,j->bi",g,b))@inv.T
    c=np.array([weights.get(k,0.) for k in names])/norm[keep]
    v=float(c@b);score=scores@c
    lever=np.einsum("i,bij,j->b",inv@c,g,inv@c)/float(c@inv@c)
    assert abs(lever.sum()-1)<1e-8
    return v,score,keys,float(1/np.sum(lever**2)),float(np.max(lever)),int(sum(np.linalg.norm(Z[ix,names.index(CROSS[0])])>1e-8 for ix in blocks.values()))
def summ(v,s,keys):
    G=len(keys);cov=G/(G-1)*s@s.T
    se=np.sqrt(cov.sum())/len(v);p=float(np.mean(v))
    return {"estimate":p,"interval95":[float(p-1.96*se),float(p+1.96*se)],
        "annual":v.tolist(),"annual_covariance":cov.tolist(),"se":float(se)}
def run(frame,states,out):
    f=load(frame,FRAME_SHA,"frozen_hwi_537_frame.json")
    g=load(states,STATE_SHA,"hwi_crossing_centre_states.json")
    assert g["original_geometry_and_receipts_replayed"] and g["original_measurement_sha256"]==ORIGINAL_MEASURE_SHA
    assert g["raster_support"]["complete_boundaries"]==532
    m={key(r):r["status"] for r in g["rows"]}
    full={};sub={}
    for yr in YEARS:
        full[yr]=[dict(r,a=tuple(r["a"]),b=tuple(r["b"]),block=tuple(r["block"]),y=-r["difference_jaccard"]) for r in f["years"][yr]]
        sub[yr]=[]
        for r in full[yr]:
            q=m[key(r)]
            if not all(q[c]["complete_raster"] for c in CATS):continue
            z=dict(r)
            for c in CATS:
                v=q[c];n=v["n_crossing"]
                assert int(n>0)==r["cross_"+c]
                if n:
                    a,b=v["measurement"]["all_open"],v["measurement"]["natural_open"]
                    p=[a["center_built_majority"],b["open_center"],a["center_tree_majority"]]
                    p.append(max(0.,1-sum(p)))
                else:p=[0.]*4
                assert abs(sum(p)-int(n>0))<1e-10
                z.update({c+"_"+s:u for s,u in zip(STATES,p)})
                z["log_cross_count_"+c]=np.log1p(n)
                z["log_selected_"+c]=np.log1p(v["n_selected"])
            sub[yr].append(z)
        assert len(full[yr])==537 and len(sub[yr])==532
    # Same common composition as preceding pooled analysis (all four states supported).
    p=np.array([[np.mean([r[c+"_"+s] for r in sub[YEARS[0]] if r["cross_"+c]]) for s in STATES] for c in CATS])
    w=p.min(axis=0);w/=w.sum()
    assert np.allclose(w,[.10284291890475564,.2617872687308033,.5207796555890359,.11459015677540502],atol=1e-10)
    F=tuple(f["model_fields"])
    assert not set(COUNT+STATE)&set(F)
    c={CROSS[0]:1.,CROSS[1]:-1.}
    cs={**c,**{cat+"_"+s:float(w[i])*(1 if j==0 else -1) for j,cat in enumerate(CATS) for i,s in enumerate(STATES[:3])}}
    designs=[("original_537",full,F,c),("matched_532",sub,F,c),
             ("count_adjusted",sub,F+COUNT,c),("state_standardized_no_counts",sub,F+STATE,cs),
             ("count_and_state_standardized",sub,F+COUNT+STATE,cs)]
    vals={};scores={};bkeys={};result={}
    for name,rows,fields,contrast in designs:
        runs=[fit(rows[y],fields,contrast) for y in YEARS]
        v=np.array([x[0] for x in runs]);s=np.stack([x[1] for x in runs]);keys=runs[0][2]
        assert all(x[2]==keys for x in runs)
        vals[name],scores[name],bkeys[name]=v,s,keys
        result[name]={**summ(v,s,keys),"boundaries":len(rows[YEARS[0]]),"blocks":len(keys),
            "annual_effective_information_blocks":[x[3] for x in runs],
            "annual_max_information_share":[x[4] for x in runs],"active_varying_blocks":[x[5] for x in runs]}
    # Exact same original point and covariance as manuscript, before interpretation.
    o=result["original_537"]
    np.testing.assert_allclose(o["estimate"],.029358512149209343,atol=1e-9,rtol=0)
    np.testing.assert_allclose(o["interval95"],[.01162460257849585,.04709242171992284],atol=1e-9,rtol=0)
    changes={}
    for a,b in (("matched_532","count_adjusted"),("matched_532","state_standardized_no_counts"),
                ("count_adjusted","count_and_state_standardized"),("state_standardized_no_counts","count_and_state_standardized")):
        assert bkeys[a]==bkeys[b]
        changes[b+"_minus_"+a]=summ(vals[b]-vals[a],scores[b]-scores[a],bkeys[a])
    ans={"method":"Original annual equal-block weighted regression and cluster-score covariance, reproduced exactly on 537; 532 fixed common sample thereafter. Fixed overlap composition; paired score uncertainty for differences. Count terms include number of crossing segments and number sampled. Standardized contrast is at equal covariates, not causal operation effect. Exploratory.",
         "common_composition":dict(zip(STATES,w.tolist())),"estimates":result,"paired_changes":changes}
    out.parent.mkdir(parents=True,exist_ok=True)
    out.write_text(json.dumps(ans,indent=2,allow_nan=False))
    print("ANNUAL_BRIDGE "+json.dumps(ans,allow_nan=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("frame","states","out"):p.add_argument("--"+k,type=Path,required=True)
    with threadpool_limits(limits=1):run(**vars(p.parse_args()))
