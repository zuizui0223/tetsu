#!/usr/bin/env python3
"""Frozen UKBMS independent regional association and prediction tests."""
import argparse,collections,csv,hashlib,io,json,math,urllib.request,zipfile
from pathlib import Path
import numpy as np
import audit_ukbms_rail_geometry as uk
import audit_local_butterfly_rail_support as lep
SEED=20261202
B=3999
CATS=("active_normal","inactive_normal","subway","tram_lightrail","other")
YEARS=(2023,2024)
SHAS={
 "geometry":("e7dc9d0b3ff7fbdb9b566f4716e2d708b7c010b555c0a8f6c594f4b17d5ef052","ukbms_rail_geometry.json","ukbms-rail-geometry-support-v1"),
 "primary":("5eca4942a9f19177a7450cfbc583ffaa3df02a7762cf26c02e73c9a45c6facda","ukbms_landscape_adjustment.json","ukbms-rail-adjustment-support-v1"),
 "alternative":("043dcabfce1d8d92c52f72d117af1682fc5dc0c34a4edb63be247510eebb14a5","ukbms_landscape_controls.json","ukbms-landscape-controls-v1")}
def load(path,key):
    sha,member,version=SHAS[key]
    if hashlib.sha256(path.read_bytes()).hexdigest()!=sha:raise ValueError("ZIP digest mismatch "+key)
    with zipfile.ZipFile(path) as z:
        members=[n for n in z.namelist() if n.rsplit("/",1)[-1]==member]
        if len(members)!=1:raise ValueError("Unexpected archive member "+key)
        d=json.loads(z.read(members[0]))
    if d["version"]!=version or len(d["sites"])!=900:raise ValueError("Wrong frozen site artifact "+key)
    return d
def read_traits():
    req=urllib.request.Request(lep.LEP_URL,headers={"User-Agent":"tetsu-ukbms-model/1.0"})
    with urllib.request.urlopen(req,timeout=60) as r:raw=r.read(8000001)
    if hashlib.sha256(raw).hexdigest()!=lep.LEP_SHA:raise ValueError("Pinned trait source changed")
    rr=list(csv.DictReader(io.StringIO(raw.decode("utf-8-sig"))))
    if len(rr)!=12448:raise ValueError("Trait rows changed")
    by=collections.defaultdict(list)
    for r in rr:by[lep.norm(r["Species"])].append(lep.norm(r["EdgeAffinity"]))
    a={"edge-associated (strong)","edge-associated (weak)"};b={"edge-avoidant (strong)","edge-avoidant (weak)"}
    known={k:float(v[0] in a) for k,v in by.items() if len(v)==1 and v[0] in a|b}
    if len(known)!=2959:raise ValueError("Known trait pool changed")
    return known
def prepare(old,primary,alternative):
    traits=read_traits();p=Path("source/ukbms");p.mkdir(parents=True,exist_ok=True)
    loc,lr=uk.source("locations",p);idx,ir=uk.source("indices",p)
    for k,v in (("locations",lr),("indices",ir)):
        for f in ("csv_sha256","doc_sha256","rows"):
            if v[f]!=old["source_receipts"][k][f]:raise ValueError("Source member mismatch")
    site,qa=uk.select(loc,idx,set(traits))
    if qa!=old["support"]:raise ValueError("Original cohort support drift")
    original={r["ordinal"]:r for r in old["sites"]}
    a={r["ordinal"]:r for r in primary["sites"]};b={r["ordinal"]:r for r in alternative["sites"]}
    if not set(original)==set(a)==set(b)=={r["ordinal"] for r in site}:raise ValueError("Site frame changed")
    source_ids=sorted(int(r["Site_Number"]) for r in loc)
    selected={source_ids[r["ordinal"]]:r for r in site}
    annual=collections.defaultdict(dict);seen={}
    for r in idx:
        s,y=int(r["SITE_CODE"]),int(r["YEAR"])
        if s not in selected or y not in YEARS:continue
        t=int(r["SPECIES_CODE"]);name=uk.norm(r["SPECIES"]);v=float(r["SITE_INDEX"])
        payload=(uk.norm(r["COUNTRY"]),name,v);key=(s,y,t)
        if key in seen:
            if seen[key]!=payload:raise ValueError("Conflicting selected site-year")
            continue
        seen[key]=payload
        if payload[0]!=selected[s]["country"]:raise ValueError("Country mismatch")
        if name in annual[s,y]:raise ValueError("Duplicate normalized species in site-year")
        annual[s,y][name]=v
    rows=[]
    for s,r in selected.items():
        k=r["ordinal"];o=original[k];q=a[k];z=b[k]
        for f,v in o.items():
            if q[f]!=v or z[f]!=v:raise ValueError("Geometry metadata changed")
        for f,v in r.items():
            if f not in ("x","y") and o[f]!=v:raise ValueError("Original site replay mismatch")
        for R in ("2000","5000"):
            if q["landcover"][R]["status"]!="complete" or z["habitat"][R]["status"]!="complete":raise ValueError("Unexpected incomplete context")
        yy=[];rr=[];rich=[];coverage=[]
        for year in YEARS:
            v=annual[s,year];pos={t for t,w in v.items() if w>0};recorded={t for t,w in v.items() if w>0 or w==-2}
            pk=pos&set(traits);rk=recorded&set(traits)
            counts={"positive":len(pos),"known":len(pk),"recorded_including_minus2":len(recorded),"known_recorded_including_minus2":len(rk)}
            if counts!=o["counts"][str(year)]:raise ValueError("Original annual trait counts changed")
            yy.append(float(np.mean([traits[t] for t in sorted(pk)])))
            rr.append(float(np.mean([traits[t] for t in sorted(rk)])))
            rich.append(math.log1p(len(pos)));coverage.append(len(pk)/len(pos))
        rows.append({"block":tuple(r["block"]),"country":r["country"],"x_km":r["x"]/1000,"y_km":r["y"]/1000,
                     "length":math.log(r["length_m"]),"sections":math.log1p(r["sections"]),"primary":q,"alternative":z,
                     "positive":yy,"recorded":rr,"rich":rich,"coverage":coverage})
    cnt=collections.Counter(r["block"] for r in rows);rows=[r for r in rows if cnt[r["block"]]>=2]
    if len(rows)!=884 or len({r["block"] for r in rows})!=66:raise ValueError("Frozen nonsingleton support changed")
    return rows
def fields(r,R,measurement):
    q=r[measurement];L=q["rail_km"][R]
    if measurement=="primary":cov=q["landcover"][R]["fractions"];road=q["roads"][R]["total_km"]
    else:cov=q["habitat"][R]["fractions"];road=sum(q["road_km"][R].values())
    if abs(sum(cov.values())-1)>1e-9 or min(cov.values())<0:raise ValueError("Invalid cover composition")
    x={k:r[k] for k in ("x_km","y_km","length","sections")}
    x.update({k:cov[k] for k in ("tree","shrub","grass","crop","built","water")})
    x["road"]=math.log1p(road)
    x.update({k:math.log1p(L[k]) for k in CATS})
    x["total_conventional"]=math.log1p(L[CATS[0]]+L[CATS[1]])
    return x
def design(rows,R,measurement,response="positive",rich=False,mode="split"):
    blocks=sorted({r["block"] for r in rows})
    by={b:[r for r in rows if r["block"]==b] for b in blocks}
    names=list(fields(rows[0],R,measurement))
    names=[k for k in names if k!="total_conventional" and (mode=="split" or k not in CATS[:2])]
    if mode=="total":names.append("total_conventional")
    if rich:names+=["rich","coverage"]
    out={}
    for y in range(2):
        out[y]={}
        for b,rr in by.items():
            zz=[]
            for r in rr:
                f=fields(r,R,measurement)
                if rich:f.update(rich=r["rich"][y],coverage=r["coverage"][y])
                zz.append([f[k] for k in names])
            X=np.asarray(zz,float);Y=np.asarray([r[response][y] for r in rr],float)
            if not np.isfinite(X).all() or not np.isfinite(Y).all():raise ValueError("Nonfinite design")
            out[y][b]=(X-X.mean(axis=0),Y-Y.mean())
    return names,blocks,out
def moments(data,blocks):
    return np.array([data[k][0].T@data[k][0]/len(data[k][1]) for k in blocks]),np.array([data[k][0].T@data[k][1]/len(data[k][1]) for k in blocks])
def solve(M,v,idx):
    s=np.sqrt(np.maximum(0,np.diag(M)));keep=s>1e-10
    if not all(keep[i] for i in idx):return None
    Q=M[np.ix_(keep,keep)]/np.outer(s[keep],s[keep])
    eig=np.linalg.eigvalsh(Q)
    if eig[-1]<=0 or eig[0]<=1e-10*eig[-1]:return None
    beta=np.zeros(len(s));beta[keep]=np.linalg.solve(Q,v[keep]/s[keep])/s[keep]
    return beta,keep,float(eig[-1]/eig[0])
def effects(rows,R,measurement,response="positive",rich=False):
    names,blocks,data=design(rows,R,measurement,response,rich)
    ids=[names.index(c) for c in CATS[:2]];G=len(blocks)
    if len(rows)<100 or G<20:raise ValueError("Fixed support gate failed")
    for R0 in ("2000","5000"):
        for c in CATS[:2]:
            if sum(np.ptp([r[measurement]["rail_km"][R0][c] for r in rows if r["block"]==b])>1e-8 for b in blocks)<20:raise ValueError("Rail varying-block gate failed")
    M=[];v=[];bet=[];drop=[];cond=[]
    for y in range(2):
        A,b=moments(data[y],blocks);M.append(A);v.append(b)
        z=solve(A.mean(0),b.mean(0),ids)
        if z is None:return {"status":"rank_deficient","fields":names}
        beta,keep,k=z;bet.append(beta);drop.append([n for n,ok in zip(names,keep) if not ok]);cond.append(k)
    rng=np.random.default_rng(SEED);draws=rng.multinomial(G,np.full(G,1/G),size=B)/G
    est=np.array(bet);M=np.array(M);v=np.array(v);boot=[]
    for w in draws:
        q=[]
        for y in range(2):
            z=solve(np.einsum("b,bij->ij",w,M[y]),w@v[y],ids)
            if z is None:break
            q.append(z[0])
        if len(q)==2:boot.append(q)
    boot=np.asarray(boot);n=len(boot)
    if n<.95*B:return {"status":"insufficient_bootstrap_rank","valid":n,"attempted":B,"fields":names}
    res={}
    for label,e,u in (("2023",est[0],boot[:,0]),("2024",est[1],boot[:,1]),("average",est.mean(0),boot.mean(1))):
        x={}
        for name,j in (("active",ids[0]),("inactive",ids[1]),("active_minus_inactive",None)):
            q=e[j] if j is not None else e[ids[0]]-e[ids[1]]
            sims=u[:,j] if j is not None else u[:,ids[0]]-u[:,ids[1]]
            x[name]={"estimate":float(q),"interval95_block_refit":[float(v) for v in np.quantile(sims,[.025,.975])]}
        res[label]=x
    gate=res["average"]["active_minus_inactive"]["interval95_block_refit"][0]>0 and all(res[str(y)]["active_minus_inactive"]["estimate"]>0 for y in YEARS)
    return {"status":"estimated","n":len(rows),"blocks":G,"fields":names,"zero_variation_dropped":drop,"condition_number_gram":cond,"valid_bootstrap":n,"effects":res,"positive_association_gate":bool(gate)}
def cv(rows,R,measurement):
    models={m:design(rows,R,measurement,mode=mode) for m,mode in (("M0","base"),("M1","split"),("M2","total"))}
    blocks=models["M1"][1];G=len(blocks);loss={}
    for name,(names,bb,data) in models.items():
        assert bb==blocks
        for y in range(2):
            for b in blocks:
                train=[k for k in blocks if k!=b]
                if len(train)<20 or sum(len(data[y][k][1]) for k in train)<100:raise ValueError("Insufficient CV train")
                A,v=moments(data[y],train);M=A.mean(0);v=v.mean(0)
                s=np.sqrt(np.maximum(0,np.diag(M)));keep=s>1e-10;Q=M[np.ix_(keep,keep)]/np.outer(s[keep],s[keep])
                for lam in (.01,.1,1.):
                    beta=np.zeros(len(s));beta[keep]=np.linalg.solve(Q+lam*np.eye(Q.shape[0]),v[keep]/s[keep])/s[keep]
                    for t in range(2):
                        X,Y=data[t][b];loss[name,lam,y,t,b]=float(np.mean((Y-X@beta)**2))
    rng=np.random.default_rng(SEED);ix=rng.integers(0,G,(B,G))
    def summary(m0,m1,lam,pairs):
        a=np.array([np.mean([loss[m0,lam,y,t,k] for y,t in pairs]) for k in blocks])
        b=np.array([np.mean([loss[m1,lam,y,t,k] for y,t in pairs]) for k in blocks])
        if a.mean()<=0 or np.any(a[ix].mean(1)<=0):raise ValueError("Zero baseline loss")
        return {"relative_gain":float(1-b.mean()/a.mean()),"baseline_mse":float(a.mean()),"candidate_mse":float(b.mean()),
                "fixed_fold_range95":[float(v) for v in np.quantile(1-b[ix].mean(1)/a[ix].mean(1),[.025,.975])],"blocks_improved":int((b<a).sum())}
    out={}
    for m in ("M0","M2"):
        spatial=[(0,0),(1,1)];cross=[(0,1),(1,0)]
        z={"spatial":summary(m,"M1",.1,spatial),"crossyear":summary(m,"M1",.1,cross)}
        for y in range(2):
            for t in range(2):z[f"{YEARS[y]}_to_{YEARS[t]}"]=summary(m,"M1",.1,[(y,t)])
        z["spatial_penalties"]={str(l):summary(m,"M1",l,spatial)["relative_gain"] for l in (.01,.1,1.)}
        z["robust_gate"]=bool(z["spatial"]["fixed_fold_range95"][0]>0 and z["crossyear"]["relative_gain"]>0 and all(z[f"{y}_to_{y}"]["relative_gain"]>0 for y in YEARS) and all(v>0 for v in z["spatial_penalties"].values()))
        out[m+"_to_M1"]=z
    return out
def main():
    p=argparse.ArgumentParser()
    for k in (*SHAS,"out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();old,primary,alternative=(load(getattr(a,k),k) for k in SHAS);rows=prepare(old,primary,alternative)
    ans={"version":"ukbms-independent-edge-model-v1","source_sha256":{k:v[0] for k,v in SHAS.items()},"cohort_replayed":True,"sites":len(rows),"blocks":66,"effects":{},"prediction":{}}
    for label,R,source,response,rich in (("primary","2000","primary","positive",False),("radius5km","5000","primary","positive",False),
       ("recorded_including_minus2","2000","primary","recorded",False),("richness_coverage","2000","primary","positive",True),("alternative_measurement","2000","alternative","positive",False)):
        ans["effects"][label]=effects(rows,R,source,response,rich)
        print(json.dumps({"effect_panel":label,"result":ans["effects"][label]},allow_nan=False),flush=True)
    for label,source in (("primary","primary"),("alternative_measurement","alternative")):
        ans["prediction"][label]=cv(rows,"2000",source)
        print(json.dumps({"prediction_panel":label,"result":ans["prediction"][label]},allow_nan=False),flush=True)
    ans["attribution"]=old["attribution"]
    ans["limits"]=["Independent GB regional monitoring but same LepTraits definitions; mostly England","Positive-index equal-species trait proportion, not absolute occupancy or abundance","Public transect center, not direct rail use; 2021 cover and 2026 map vs 2023/24 surveys","Within-block associations and centered prediction; no causal or operation-history inference","Alternative measurement same sites, not independent replication"]
    uk.write(a.out,ans)
if __name__=="__main__":main()
