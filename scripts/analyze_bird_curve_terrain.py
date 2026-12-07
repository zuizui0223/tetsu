"""Railway curvature and bird sharing with same-window terrain and vegetation controls."""
import json
from collections import Counter
import numpy as np
import pandas as pd
from analyze_bird_boundary_curves import docs,work,read,rows,group,frame,reaches,key,fit,predict,ACTIVE,INACTIVE
cache=work/"curve_terrain_cache"
states=("active","inactive")
env=["slope","valley","elevation","nearwood","nearlowveg","outerwood","outerlowveg"]
geom=["curve_active","curve_inactive"]
term=dict(zip(geom,[1,-1]))
def exploratory(sample,cols,y,term):
    # A smaller descriptive fit for the strict subsets, with block fixed effects.
    from scipy.stats import t
    d=pd.DataFrame(sample)
    if d.empty:return {"status":"empty"}
    groups=np.array([str((z["continent"],z["block"])) for z in sample])
    labels,idx,n=np.unique(groups,return_inverse=True,return_counts=True)
    a=d[cols+[y]].to_numpy(float)
    for j,k in enumerate(n):
        sel=idx==j
        a[sel]=(a[sel]-a[sel].mean(0))/np.sqrt(k)
    x=a[:,:-1];out=a[:,-1]
    c=np.array([term.get(f,0) for f in cols])
    pinv=np.linalg.pinv(x,rcond=1e-9)
    rank=np.linalg.matrix_rank(x)
    df=len(out)-len(labels)-rank
    informative=sum(np.any(abs(x[idx==j])>1e-9) for j in range(len(labels)))
    support=dict(n=len(out),blocks=len(labels),informative=int(informative),df=int(df))
    if df<5 or informative<5 or not np.allclose(c,c@pinv@x):return dict(**support,status="insufficient")
    b=pinv@out;est=c@b
    scores=np.bincount(idx,weights=(c@pinv)*(out-x@b))
    half=t.ppf(.975,informative-1)*np.linalg.norm(scores)*np.sqrt(informative/(informative-1))
    return dict(**support,estimate=est,ci95=[est-half,est+half])
def main():
    w=pd.read_csv(docs/"bird_curve_terrain_windows.csv.gz")
    veg=pd.read_csv(cache/"along_vegetation.csv")
    assert len(veg)==len(w)==2166
    w=pd.concat([w,veg],axis=1)
    summary=w.dropna(subset=env).groupby(["edge","state"])[env+["turn_per_km"]].median()
    vegetation={key(r):r["measurement"] for r in read(work/"hwi_prediction_529/measurement.zip","hwi_vegetation_measurement.json")["rows"] if r.get("measurement")}
    controls=list(frame["model_fields"])+[t+s for s in states for t in ("count_","reach_")]
    local=[k+"_"+s for s in states for k in env]
    regional=["woody","low_natural_vegetation"]
    frame_rows=[]
    for i,r in enumerate(rows):
        if key(r) not in vegetation or any(r["cross_"+s+"_normal"] and (i,s) not in summary.index for s in states):continue
        z=dict(r,edge=i)
        for f in frame["model_fields"]:z[f]=np.mean([a[i][f] for a in frame["years"].values()])
        for f in regional:z[f]=vegetation[key(r)][f]["cover_fraction"]
        for s in states:
            net=reaches[key(r)][s+"_normal"]
            z["count_"+s]=np.log1p(net["crossings"]);z["reach_"+s]=np.log1p(net["reach_km"])
            present=(i,s) in summary.index
            for f in env:z[f+"_"+s]=summary.loc[(i,s),f] if present else 0
            z["curve_"+s]=(summary.loc[(i,s),"turn_per_km"]-11.7473454)/22.67040067 if present else 0
        for g in ("low","high"):z[g]=np.mean([group[y,key(r)]["photo_"+g] for y in frame["years"]])
        z["relative"]=z["low"]-z["high"]
        frame_rows.append(z)
    both=[z for z in frame_rows if z[ACTIVE] and z[INACTIVE]]
    paired=[z for z in both if all(abs(z[f+"_active"]-z[f+"_inactive"])<=lim+1e-10 for f,lim in (("slope",3),("valley",2/9),("elevation",100),("nearwood",.25),("nearlowveg",.25)))]
    adjusted=controls+regional+local
    result={}
    for label,sample,cols in (("original",frame_rows,controls),("adjusted",frame_rows,adjusted),("paired",paired,adjusted)):
        result[label]={g:fit(sample,cols+geom,g,term) for g in ("low","high","relative")}
    result["omit_continent"]={c:{g:fit([z for z in frame_rows if z["continent"]!=c],adjusted+geom,g,term) for g in ("low","relative")} for c in sorted({z["continent"] for z in frame_rows})}
    result["status_specific"]={s:fit(frame_rows,adjusted+geom,"low",{"curve_"+s:1}) for s in states}
    d=pd.DataFrame(frame_rows)
    b=np.array([str((r["continent"],tuple(r["block"]))) for r in frame_rows])
    for label,groups in (("block",b),("continent",d.continent.to_numpy())):
        result[label]={}
        for g in ("low","relative"):
            y=d[g].to_numpy();loss=np.zeros((len(y),2))
            for h in np.unique(groups):
                tr=groups!=h
                traincells={tuple(c) for r,t in zip(frame_rows,tr) if t for c in (r["a"],r["b"])}
                testcells={tuple(c) for r,t in zip(frame_rows,tr) if not t for c in (r["a"],r["b"])}
                assert traincells.isdisjoint(testcells)
                for j,cols in enumerate((adjusted,adjusted+geom)):
                    x=d[cols].to_numpy();loss[~tr,j]=(predict(x[tr],y[tr],x[~tr],b[tr])-y[~tr])**2
            loss=pd.DataFrame(loss,columns=["base","curve"]).assign(block=b,continent=d.continent).groupby(["continent","block"]).mean()
            def gain(x):return 100*(1-x.curve.mean()/x.base.mean())
            result[label][g]={"gain_pct":gain(loss),"by_continent":{c:gain(x) for c,x in loss.groupby(level=0)}}
    import gzip
    from analyze_bbs_rail_validation import presence,similarity
    records=json.loads(gzip.decompress((docs/"bbs_cell_incidences.json.gz").read_bytes()))["rows"]
    det={(tuple(rec["cell"]),rec["year"]):presence(rec) for rec in records}
    shared=[]
    for z in frame_rows:
        a,b=key(z)
        val=[]
        for yr in (2023,2024,2025):
            if (a,yr) not in det or (b,yr) not in det:break
            pair=[similarity(det[a,yr][g],det[b,yr][g]) for g in ("low","high")]
            if None in pair:break
            val.append(pair)
        if len(val)==3:
            low,high=np.mean(val,axis=0)
            shared.append(dict(z,bbs_low=low,bbs_relative=low-high))
    bbscols=[ACTIVE,INACTIVE,"horizontal","mean_tree_consensus_fullcell","mean_bio1","mean_log_population_density","mean_log_road_density","count_active","count_inactive","reach_active","reach_inactive"]+local+regional+geom
    result["independent_bbs"]={g:fit(shared,bbscols,g,term) for g in ("low","bbs_low","relative","bbs_relative")}
    traffic=w[(w.state=="active")&w.daily.gt(0)].copy()
    # A boundary can contain lines in both traffic classes. Keep both counts in the inventory.
    traffic["service"]=np.where(traffic.daily>=20,"busy","lower")
    freq=traffic.groupby(["edge","service"]).turn_per_km.median()
    sub=[]
    for z in frame_rows:
        i=z["edge"]
        if i not in freq.index.get_level_values(0):continue
        r=z.copy()
        for cl in ("busy","lower"):
            has=(i,cl) in freq.index
            r["present_"+cl]=int(has)
            r["turn_"+cl]=(freq[i,cl]-11.7473454)/22.67040067 if has else 0
        sub.append(r)
    freqcols=[ACTIVE,INACTIVE,"present_busy","present_lower","turn_busy","turn_lower","mean_log_observations","mean_log_observers","mean_tree_consensus_fullcell","slope_active","valley_active","nearwood_active","nearlowveg_active","curve_inactive"]
    result["traffic"]={"windows":traffic.service.value_counts().to_dict(),"eligible":{cl:sum(z["present_"+cl] for z in sub) for cl in ("busy","lower")},"median_daily":traffic.groupby("service").daily.median().to_dict(),"fits":{g:fit(sub,freqcols,g,{"turn_busy":1,"turn_lower":-1}) for g in ("low","relative")}}
    reduced=["mean_log_observations","mean_tree_consensus_fullcell","mean_log_road_density"]
    result["paired_descriptive"]={g:exploratory(paired,reduced+geom,g,term) for g in ("low","relative")}
    result["traffic"]["descriptive"]={g:exploratory(sub,freqcols,g,{"turn_busy":1,"turn_lower":-1}) for g in ("low","relative")}
    # Compare a common curvature slope with a traffic-specific slope in held-out US blocks.
    # A reparameterized common term plus a difference term makes the models nested.
    fd=pd.DataFrame(sub)
    fg=np.array([str((z["continent"],z["block"])) for z in sub])
    fd["common_turn"]=fd.turn_busy+fd.turn_lower
    fd["difference_turn"]=(fd.turn_busy-fd.turn_lower)/2
    fbase=[c for c in freqcols if c not in ("turn_busy","turn_lower")]+["common_turn"]
    traffic_gain={}
    for g in ("low","relative"):
        loss=np.zeros((len(fd),2));y=fd[g].to_numpy()
        for hold in np.unique(fg):
            tr=fg!=hold
            assert fd.loc[tr,["present_busy","present_lower"]].sum().min()>0
            for j,cols in enumerate((fbase,fbase+["difference_turn"])):
                x=fd[cols].to_numpy()
                loss[~tr,j]=(predict(x[tr],y[tr],x[~tr],fg[tr])-y[~tr])**2
        mse=pd.DataFrame(loss).groupby(fg).mean().mean()
        traffic_gain[g]=100*(1-mse[1]/mse[0])
    result["traffic"]["exploratory_block_prediction_gain_pct"]=traffic_gain
    result["traffic"]["descriptive_low_slopes"]={cl:exploratory(sub,freqcols,"low",{"turn_"+cl:1}) for cl in ("busy","lower")}
    result["support"]={"original":len(rows),"boundaries":len(d),"both":len(both),"paired":len(paired),"complete_windows":len(w.dropna(subset=env)),"zero_traffic_windows":int(w.daily.eq(0).sum())}
    assert all(abs(z["low"]-z["high"]-z["relative"])<1e-12 for z in frame_rows)
    coords=np.load(cache/"shape_samples.npz")["coords"][:,4,0]
    w.insert(0,"window",np.arange(len(w)))
    w["crossing_lon"],w["crossing_lat"]=coords.T
    w.to_csv(docs/"bird_curve_site_environment.csv.gz",index=False)
    (docs/"bird_curve_terrain_results.json").write_text(json.dumps(result,indent=2,allow_nan=False,default=lambda x:x.item()))
    print(json.dumps(result))
if __name__=="__main__":main()
