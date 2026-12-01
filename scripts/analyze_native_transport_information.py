#!/usr/bin/env python3
"""Fixed native-support held-out transport information audit; no raw census."""
import json,math,sys
from pathlib import Path
import numpy as np
import analyze_native_context_transfer as old
R=old.R
Y=old.Y
LAM=old.LAM
P=old.PRIMARY
OTHER=("log_subway","log_tram_lightrail")
TOTAL="log_total_normal_rail"
MODELS={
    "env":(),
    "road":("road",),
    "active":("active",),
    "inactive":("inactive",),
    "rail":("active","inactive"),
    "road_active":("road","active"),
    "road_inactive":("road","inactive"),
    "full":("road","active","inactive"),
    "total_rail":("total",),
    "road_total_rail":("road","total"),
}
CONTRASTS={
    "road_vs_env":("env","road"),
    "rail_vs_env":("env","rail"),
    "full_vs_env":("env","full"),
    "rail_given_road":("road","full"),
    "road_given_rail":("rail","full"),
    "active_given_road_inactive":("road_inactive","full"),
    "inactive_given_road_active":("road_active","full"),
    "active_given_road":("road","road_active"),
    "inactive_given_road":("road","road_inactive"),
    "total_rail_given_road":("road","road_total_rail"),
    "status_split_given_road_total":("road_total_rail","full"),
}
MODES=("spatial","spatiotemporal","2023_to_2023","2023_to_2024","2024_to_2023","2024_to_2024")
REFERENCES=[]
CALL=0

def data_total(rows,road):
    fields,data=old.annual_data(rows,road)
    if not set(OTHER)<=set(fields):raise ValueError("prior urban rail columns missing")
    for y in Y:
        lookup={r["key"]:r for r in rows[y]}
        for k,(x,t,z,keys) in list(data[y].items()):
            v=np.array([math.log1p(math.expm1(lookup[i][R.b.ACTIVE])+math.expm1(lookup[i][R.b.INACTIVE])) for i in keys])
            data[y][k]=(np.column_stack((x,v-v.mean())),t,z,keys)
    return fields+(TOTAL,),data

def fit(train,keys,cols):
    A=np.concatenate([train[k][0][:,cols] for k in keys])
    b=np.concatenate([train[k][1] for k in keys])
    w=np.concatenate([np.full(len(train[k][1]),1/(len(keys)*len(train[k][1]))) for k in keys])
    sd=np.sqrt((w[:,None]*A*A).sum(axis=0))
    keep=sd>1e-10
    Z=A[:,keep]/sd[keep]
    return keep,sd,Z.T@(w[:,None]*Z),Z.T@(w*b)

def loss(model,lam,test,cols):
    keep,sd,m,v=model
    coef=np.linalg.solve(m+lam*np.eye(len(v)),v)/sd[keep]
    pred=test[0][:,cols][:,keep]@coef
    return float(np.mean((test[1]-pred)**2))

def compare_losses(a,b):
    q=old.boot_summary(a,b)
    q["candidate_mse"]=q.pop("context_mse")
    return q

def evaluate(f,data,road,other):
    blocks=sorted(data[Y[0]])
    transport={"active":R.b.ACTIVE,"inactive":R.b.INACTIVE,"road":road,"total":TOTAL}
    forbidden=set(transport.values())| (set() if other else set(OTHER))
    env=tuple(x for x in f if x not in forbidden)
    models={name:tuple(f.index(x) for x in f if x in set(env)|{transport[v] for v in terms}) for name,terms in MODELS.items()}
    # The full conditional model is exactly the previous additive model.
    if other and models["full"]!=tuple(range(len(f)-1)):raise ValueError("old additive columns not reproduced")
    losses={}
    for a in Y:
        for hold in blocks:
            train=[k for k in blocks if k!=hold]
            for name,cols in models.items():
                m=fit(data[a],train,cols)
                for lam in LAM:
                    for b in Y:
                        losses[(a,b,hold,name,lam)]=loss(m,lam,data[b][hold],cols)
    def arr(name,lam,mode):
        ab=[(a,b) for a in Y for b in Y if (a==b if mode=="spatial" else a!=b if mode=="spatiotemporal" else mode==a+"_to_"+b)]
        return np.array([np.mean([losses[(a,b,k,name,lam)] for a,b in ab]) for k in blocks])
    results={}
    for name,(base,candidate) in CONTRASTS.items():
        results[name]={str(lam):{mode:compare_losses(arr(base,lam,mode),arr(candidate,lam,mode)) for mode in MODES} for lam in LAM}
    mse={name:{str(lam):{mode:float(arr(name,lam,mode).mean()) for mode in MODES} for lam in LAM} for name in models}
    decisions={}
    for name,z in results.items():
        p=z[str(P)]
        decisions[name]={"spatial_positive":p["spatial"]["relative_gain"]>0,
                         "crossyear_positive":p["spatiotemporal"]["relative_gain"]>0,
                         "both_same_year_positive":all(p[y+"_to_"+y]["relative_gain"]>0 for y in Y),
                         "all_spatial_penalties_positive":all(z[str(l)]["spatial"]["relative_gain"]>0 for l in LAM),
                         "fixed_fold_spatial_range_positive":p["spatial"]["fixed_fold_loss_resampling_range95"][0]>0}
    # Per-block losses preserve paired comparisons for subsequent audit.
    raw=[{"continent":k[0],"block":k[1],"losses":{name:{str(lam):{a+"_to_"+b:losses[(a,b,k,name,lam)] for a in Y for b in Y} for lam in LAM} for name in models}} for k in blocks]
    return {"environment_fields":list(env),"model_fields":{k:[f[i] for i in v] for k,v in models.items()},"mse":mse,"comparisons":results,"decisions":decisions,"block_losses":raw}

def cv(rows,road,contrast):
    global CALL
    label,ref=REFERENCES[CALL];CALL+=1
    f,data=data_total(rows,road);blocks=sorted(data[Y[0]])
    n=sum(len(v[1]) for v in data[Y[0]].values())
    if (n,len(blocks))!=(ref["n_cells"],ref["n_blocks"]):raise ValueError("native context frame drift")
    primary=evaluate(f,data,road,False)
    secondary=evaluate(f,data,road,True)
    maxerr=0.
    for lam in LAM:
        for mode in MODES:
            expected=ref["comparisons"]["all_context_"+str(lam)][mode]["baseline_mse"]
            actual=secondary["mse"]["full"][str(lam)][mode]
            maxerr=max(maxerr,abs(actual-expected))
    if maxerr>1e-12:raise ValueError("prior additive heldout MSE drift")
    return {"status":"estimated","label":label,"n_cells":n,"n_blocks":len(blocks),"continents":ref["continents"],
            "road_term":road,"prior_full_mse_replay_maxerr":maxerr,
            "primary_no_other_urban_rail":primary,"secondary_condition_other_urban_rail":secondary}

def brief(q):
    out={k:v for k,v in q.items() if k not in ("primary_no_other_urban_rail","secondary_condition_other_urban_rail")}
    for k in ("primary_no_other_urban_rail","secondary_condition_other_urban_rail"):
        z=q[k]
        out[k]={"comparisons":{name:{str(lam):{mode:res[str(lam)][mode] for mode in ("spatial","spatiotemporal","2023_to_2023","2024_to_2024")} for lam in LAM} for name,res in z["comparisons"].items()},
                "decisions":z["decisions"],"primary_mse":{name:res[str(P)] for name,res in z["mse"].items()}}
    # Limit stdout to primary penalty and spatial sensitivity gain, all values retained in artifact.
    for k in ("primary_no_other_urban_rail","secondary_condition_other_urban_rail"):
        z=out[k]
        z["comparisons"]={name:{"primary":res[str(P)],"spatial_gains":{l:rr["spatial"]["relative_gain"] for l,rr in res.items()}} for name,res in z["comparisons"].items()}
    return out

def selftest():
    old.selftest()
    # A new block is never used by the estimator. A known linear contrast is recovered.
    data={("X",i):(np.array([[-1.,-2.],[1.,2.]]),np.array([-3.,3.]),np.zeros(3),()) for i in range(3)}
    m=fit(data,[("X",0),("X",1)],(0,))
    assert loss(m,.000000001,data["X",2],(0,))<1e-12
    assert abs(compare_losses([2,4],[1,2])["relative_gain"]-.5)<1e-12

def main():
    global REFERENCES
    mode=sys.argv.pop(1);selftest()
    i=sys.argv.index("--context-reference");reference=Path(sys.argv[i+1]);del sys.argv[i:i+2]
    q=json.loads(reference.read_text())
    if mode=="plantbird":
        if q["version"]!="context-transfer-plantbird-v1":raise ValueError("wrong context reference")
        REFERENCES=[(k,q["results"][k]) for k in ("height","open")]
        output=Path(sys.argv[sys.argv.index("--out")+1])
        runner=old.plantbird
    elif mode=="butterfly":
        if q["version"]!="context-transfer-butterfly-v1":raise ValueError("wrong context reference")
        REFERENCES=[(k,q["results"][k]) for k in ("100000_0.8_0.25","100000_0.8_0.5","200000_0.8_0.25")]
        output=Path(sys.argv[sys.argv.index("--context-out")+1])
        runner=old.butterfly
    else:raise ValueError("unknown mode")
    old.cv=cv;old.brief=brief
    runner()
    if CALL!=len(REFERENCES):raise ValueError("missing fixed panel")
    v=json.loads(output.read_text())
    v["version"]="native-transport-information-"+mode+"-v1"
    v["context_reference_sha256"]=old.c.digest(reference)
    for k,z in v["results"].items():z.pop("predicted_group_contrast",None)
    v["limits"]="Within-block centered response; no causal interpretation, no new observations, same fixed source and geography; fold loss resampling descriptive, overlapping training folds."
    output.write_text(json.dumps(v,allow_nan=False))
if __name__=="__main__":main()
