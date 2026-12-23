"""Measure bends on mapped railway crossings and compare regional bird sharing by status."""
from collections import Counter
from functools import lru_cache
from pathlib import Path
from zipfile import ZipFile
import gzip,json
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from pyproj import Transformer
import shapely as sh
from analyze_seasonal_rail_resources import ACTIVE,INACTIVE,safe_fit
from analyze_hwi_reach_vegetation_prediction import predict

docs=Path(__file__).resolve().parents[1]/"docs/railway_edges"
work=docs.parents[2]
def read(path,member=None):
    with ZipFile(path) as z:return json.loads(z.read(member or z.namelist()[0]))
frame=read(work/"plant_bird_bridge/bird537.zip")
rows=frame["years"]["2023"]
key=lambda r:tuple(sorted((tuple(r["a"]),tuple(r["b"]))))
reaches={key(r):r for r in read(work/"hwi_prediction_529/reach.zip","rail_component_reach.json")["edges"]}
group={(str(r["year"]),tuple(sorted(map(tuple,r["edge"])))):r for r in json.loads(gzip.decompress((docs/"bbs_landscape_frame.json.gz").read_bytes()))["rows"]}
@lru_cache(None)
def project(zone,north):
    return Transformer.from_crs(4326,(32600 if north else 32700)+zone,always_xy=True).transform

def profiles(sample_5km=None):
    inv=Transformer.from_crs(6933,4326,always_xy=True)
    edges=[]
    for row in rows:
        a,b=key(row);x=max(a[0],b[0])*200000-17400000;y=max(a[1],b[1])*200000-7400000
        edges.append(sh.LineString([inv.transform(x,y),inv.transform(x+200000*(a[0]==b[0]),y+200000*(a[1]==b[1]))]))
    tree=sh.STRtree(edges);found=[]
    paths=sorted((work/"world_bird_gps/rail").glob("*/*.parquet"));assert len(paths)==16
    for path in paths:
        for batch in pq.ParquetFile(path).iter_batches(batch_size=40000,columns=["id","geometry","rail_flags","class"]):
            geom=sh.from_wkb(batch.column("geometry").to_numpy(zero_copy_only=False))
            ids,eids=tree.query(geom,predicate="crosses")
            for j,e in zip(ids,eids):
                r=rows[e];line=geom[j]
                if line.geom_type!="LineString" or line.bounds[2]-line.bounds[0]>180 or batch.column("class")[j].as_py() not in ("standard_gauge","narrow_gauge","unknown"):continue
                flags=batch.column("rail_flags")[j].as_py() or []
                if any("is_under_construction" in f["values"] or (f.get("between") not in (None,[],[0,1]) and set(f["values"])&{"is_abandoned","is_disused"}) for f in flags):continue
                status="inactive" if any(set(f["values"])&{"is_abandoned","is_disused"} for f in flags) else "active"
                if not r["cross_"+status+"_normal"]:continue
                for p in sh.get_parts(line.intersection(edges[e])):
                    if p.geom_type!="Point":continue
                    proj=project(min(60,int((p.x+180)//6)+1),p.y>=0)
                    g=sh.transform(line,proj,interleaved=False);at=g.project(sh.Point(*proj(p.x,p.y)))
                    for km in (1,5):
                        half=500*km
                        if min(at,g.length-at)<half:continue
                        coords=sh.get_coordinates(sh.line_interpolate_point(g,at+np.arange(-half,half+1,100)))
                        if km==5 and sample_5km is not None:
                            sample_5km(int(e),status,p,coords)
                        delta=np.diff(coords,axis=0);angle=np.unwrap(np.arctan2(delta[:,1],delta[:,0]))
                        signed=np.rad2deg(np.diff(angle))
                        turn=np.abs(signed)
                        flags_turn=np.where(turn>=10,np.sign(signed),0)
                        starts=(flags_turn!=0)&(flags_turn!=np.r_[0,flags_turn[:-1]])
                        curves_per_km=starts.sum()/km
                        found.append((int(e),status,km,float(turn.sum()/km),float(curves_per_km),
                            float(np.linalg.norm(coords[-1]-coords[0])/(1000*km))))
    return pd.DataFrame(found,columns=["edge","state","km","turn_per_km","bends10_per_km","chord_ratio"])

def fit(rows2,fields,response,term):
    return safe_fit(rows2,fields,response,term)
def analyze(data,km):
    v=data[data.km.eq(km)].groupby(["edge","state"]).agg(turn=("turn_per_km","median"),chord=("chord_ratio","median"),bends=("bends10_per_km","median"),pieces=("km","size"))
    out=[];fields=list(frame["model_fields"])
    for i,r in enumerate(rows):
        states=("active","inactive")
        if any(r["cross_"+s+"_normal"] and (i,s) not in v.index for s in states):continue
        line={};extras={}
        for s in states:
            typ=s+"_normal";net=reaches[key(r)][typ]
            line[s]=float(v.loc[(i,s),"turn"]) if (i,s) in v.index else None
            extras["count_"+s]=np.log1p(net["crossings"])
            extras["reach_"+s]=np.log1p(net["reach_km"])
        out.append((i,line,extras))
    vals=[x for _,l,_ in out for x in l.values() if x is not None]
    lo,med,hi=np.quantile(vals,[.25,.5,.75])
    prepared=[]
    for i,line,extras in out:
        r=rows[i]
        row=dict(r);byyear=[]
        for y,records in frame["years"].items():
            z=records[i];assert key(z)==key(r)
            obs=group[(y,key(r))]
            assert abs(obs["photo_low"]-obs["photo_high"]+z["difference_jaccard"])<1e-10
            byyear.append({**z,"low":obs["photo_low"],"high":obs["photo_high"],"relative":obs["photo_low"]-obs["photo_high"]})
        for k in fields+["low","high","relative"]:row[k]=np.mean([b[k] for b in byyear])
        row.update(extras)
        for s,val in line.items():
            row["bend_"+s]=float(val>med) if val is not None else 0
            row["continuous_"+s]=(val-med)/(hi-lo) if val is not None else 0
        prepared.append(row)
    controls=fields+list(extras);flags=["bend_active","bend_inactive"]
    terms={"less_curved":{ACTIVE:1,INACTIVE:-1},"more_curved":{ACTIVE:1,INACTIVE:-1,"bend_active":1,"bend_inactive":-1},
        "interaction":{"bend_active":1,"bend_inactive":-1},"active_curved_minus_straight":{"bend_active":1},"inactive_curved_minus_straight":{"bend_inactive":1}}
    result={y:{k:fit(prepared,controls+flags,y,t) for k,t in terms.items()} for y in ("low","high","relative")}
    result["continuous"]={y:fit(prepared,controls+["continuous_active","continuous_inactive"],y,{"continuous_active":1,"continuous_inactive":-1}) for y in ("low","high","relative")}
    result["support"]={"boundaries":len(out),"states":dict(Counter(f"{int(l['active'] is not None)}/{int(l['inactive'] is not None)}" for _,l,_ in out)),
       "median_deg_km":med,"quartiles":[lo,hi],"continents":dict(Counter(r["continent"] for r in prepared)),
       "curve_counts":{s:[sum(l[s] is not None and l[s]<=med for _,l,_ in out),sum(l[s] is not None and l[s]>med for _,l,_ in out)] for s in states},
       "windows":len(data[data.km.eq(km)])}
    # Geometry alternatives and within-year fits on exactly the same set of edges.
    for metric in ("turn","bends","chord"):
        lookup={(i,s):float(v.loc[(i,s),metric]) for i,l,_ in out for s in states if l[s] is not None}
        if metric=="chord":lookup={k:1-z for k,z in lookup.items()}
        for form in (("raw","capped95") if metric=="turn" else ("raw",)):
            cap=np.quantile(list(lookup.values()),.95) if form=="capped95" else np.inf
            vals={k:min(z,cap) for k,z in lookup.items()}
            a,m,b=np.quantile(list(vals.values()),[.25,.5,.75]);scale=b-a if b>a else 1
            for row,(i,l,_) in zip(prepared,out):
                for st in states:row["shape_"+st]=(vals[i,st]-m)/scale if (i,st) in vals else 0
            names=["shape_active","shape_inactive"];term={names[0]:1,names[1]:-1}
            estimates={}
            for response in ("low","high","relative"):
                estimates[response]={n:fit(prepared,controls+names,response,t) for n,t in (("interaction",term),("active",{names[0]:1}),("inactive",{names[1]:1}))}
            result[metric+"_"+form]={"scale":scale,"estimates":estimates}
            if metric=="turn" and form=="raw":
                fits={}
                for y in frame["years"]:
                    yr=[]
                    for row,(i,l,_) in zip(prepared,out):
                        z=frame["years"][y][i]
                        yr.append({**row,**z,"relative":group[(y,key(z))]["photo_difference"]})
                    fits[y]=fit(yr,controls+names,"relative",term)
                result["yearly_continuous"]=fits
                result["omit_continent"]={c:fit([z for z in prepared if z['continent']!=c],controls+names,"relative",term) for c in sorted(set(z['continent'] for z in prepared))}
    result["original_controls_only"]=fit(prepared,fields+["continuous_active","continuous_inactive"],"relative",{"continuous_active":1,"continuous_inactive":-1})
    result["shape"]={s:v.xs(s,level="state")[["turn","bends","chord","pieces"]].median().to_dict() for s in states}
    # Geographic prediction using continuous curvature. Median/IQR are absorbed by
    # standardisation in the fold and the included rail-status main effects.
    d=pd.DataFrame(prepared);blocks=np.array([str((r["continent"],r["block"])) for r in prepared])
    for split,labels in (("block",blocks),("continent",d.continent.to_numpy())):
        err=[]
        for h in np.unique(labels):
            train=labels!=h;test=~train
            assert set(blocks[train]).isdisjoint(blocks[test])
            preds=[]
            for cols in (controls,controls+["continuous_active","continuous_inactive"]):
                X=d[cols].to_numpy()
                preds.append(predict(X[train],d.relative.to_numpy()[train],X[test],blocks[train]))
            err.extend(zip(blocks[test],(preds[0]-d.relative.to_numpy()[test])**2,(preds[1]-d.relative.to_numpy()[test])**2))
        mse=pd.DataFrame(err,columns=["block","base","curve"]).groupby("block").mean()
        result[split+"_prediction_gain_pct"]=100*(1-mse.curve.mean()/mse.base.mean())
    from analyze_bbs_rail_validation import presence,similarity
    archive=json.loads(gzip.decompress((docs/"bbs_cell_incidences.json.gz").read_bytes()))["rows"]
    detections={(tuple(z["cell"]),z["year"]):presence(z) for z in archive}
    matched=[]
    for row in prepared:
        a,b=key(row);diff=[]
        for yr in (2023,2024,2025):
            if (a,yr) not in detections or (b,yr) not in detections:break
            value=[similarity(detections[a,yr][g],detections[b,yr][g]) for g in ("low","high")]
            if None in value:break
            diff.append(value[0]-value[1])
        if len(diff)==3:matched.append({**row,"bbs":float(np.mean(diff))})
    # Fit the identical reduced design in both sources on exactly the shared boundaries.
    common=[ACTIVE,INACTIVE,"horizontal","mean_tree_consensus_fullcell","mean_bio1","mean_log_population_density","mean_log_road_density",
       "reach_active","reach_inactive","count_active","count_inactive","continuous_active","continuous_inactive"]
    term={"continuous_active":1,"continuous_inactive":-1}
    result["matched_sources"]={y:fit(matched,common,y,term) for y in ("relative","bbs")}
    return result

if __name__=="__main__":
    data=profiles()
    data.to_csv(docs/"bird_boundary_curve_windows.csv.gz",index=False)
    result={str(k):analyze(data,k) for k in (1,5)}
    available=data[data.km.eq(5)][["edge","state"]].drop_duplicates()
    matched=analyze(data[data.km.eq(1)].merge(available,validate="many_to_one"),1)
    result["1_on_5km_supported_states"]={k:matched[k] for k in ("support","continuous")}
    (docs/"bird_boundary_curve_results.json").write_text(json.dumps(result,indent=2,default=lambda x:x.item(),allow_nan=False))
    for k in ("1","5"):print(k,result[k]["relative"]["interaction"])
