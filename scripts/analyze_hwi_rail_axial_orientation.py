"""Global fixed-lag directional association; BBS multi-distance sensitivity.

Geodesic axial alignment of each cell's rail tensor with the direction to
its paired cell. Global photo only one lattice lag, not a distance-decay
experiment. BBS expands within the existing blocks, <=600km, fixed endpoints.
"""
import argparse,json,math
from pathlib import Path
from collections import defaultdict
from itertools import combinations
import numpy as np
from pyproj import Transformer,Geod
from threadpoolctl import threadpool_limits
from analyze_hwi_centre_state_annual_bridge import load,FRAME_SHA,YEARS,CATS,CROSS,key,fit,summ
from analyze_bbs_rail_validation import read,presence,similarity,joined

G=Geod(ellps="WGS84")
INV=Transformer.from_crs(6933,4326,always_xy=True)
ALIGN=tuple("align_"+c for c in CATS)
COH=tuple("coh_"+c for c in CATS)
AVAIL=tuple("avail_"+c for c in CATS)
DIST=("log_dist","north_axis","diagonal_axis","dist_north","dist_diagonal")

def centre(c):return INV.transform(-17400000+200000*(c[0]+.5),-7400000+200000*(c[1]+.5))
def direction(a,b,lookup=None):
    az,baz,d=G.inv(*centre(a),*centre(b));d=abs(d)/1000
    t=np.deg2rad(2*np.array([az,baz]))
    co,si=np.cos(t),np.sin(t)
    z={"km":d,"log_dist":math.log(d/200),"north_axis":float(co.mean()),"diagonal_axis":float(si.mean())}
    z.update(dist_north=z["log_dist"]*z["north_axis"],dist_diagonal=z["log_dist"]*z["diagonal_axis"])
    if lookup is not None:
        for c in CATS:
            x,y=(lookup[v][c] for v in (a,b))
            v=[x,y]
            p=float(np.mean([r["cos2"]*co[i]+r["sin2"]*si[i] for i,r in enumerate(v)]))
            z["align_"+c]=p
            z["coh_"+c]=float(np.mean([r["coherence"] for r in v]))
            z["avail_"+c]=float(np.mean([r["km"]>0 for r in v]))
            z["dist_align_"+c]=p*z["log_dist"]
    return z

def global_model(frame,lookup):
    annual={}
    for y in YEARS:
        annual[y]=[dict(r,a=tuple(r["a"]),b=tuple(r["b"]),block=tuple(r["block"]),y=-r["difference_jaccard"],
                        **direction(*key(r),lookup)) for r in frame["years"][y]]
    assert all(len(v)==537 for v in annual.values())
    F=tuple(frame["model_fields"])
    c={CROSS[0]:1.,CROSS[1]:-1.}
    outputs={}
    # Horizontal already in original model; geodesic distance and diagonal
    # axis handle remaining small geographic differences in adjacent bearings.
    controls=F+("log_dist","diagonal_axis")
    for name,fields,terms in (
       ("original",F,{"status":c}),
       ("direction_context",controls,{"status":c}),
       ("rail_orientation",controls+COH+AVAIL+ALIGN,{"status":c,
         "active_alignment":{ALIGN[0]:1.},"inactive_alignment":{ALIGN[1]:1.},
         "status_alignment_difference":{ALIGN[0]:1.,ALIGN[1]:-1.}})):
        z={}
        for term,weights in terms.items():
            runs=[fit(annual[y],fields,weights) for y in YEARS]
            assert all(r[2]==runs[0][2] for r in runs)
            z[term]=summ(np.array([r[0] for r in runs]),np.stack([r[1] for r in runs]),runs[0][2])
        outputs[name]=z
    assert abs(outputs["original"]["status"]["estimate"]-.029358512149209343)<1e-9
    rows=annual[YEARS[0]]
    return {"n":len(rows),"geodesic_km_quantiles":np.quantile([r["km"] for r in rows],[0,.25,.5,.75,1]).tolist(),
            "alignment_quantiles":{c:np.quantile([r["align_"+c] for r in rows],[0,.25,.5,.75,1]).tolist() for c in CATS},
            "effects":outputs}

def bbs_rows(lookup=None):
    df,_=joined()
    one=df[(df.year==2023)&df.bbs_difference.notna()]
    assert len(one)==182
    groups=defaultdict(set)
    for r in one.to_dict("records"):
        groups[r["block"]].update(r["edge"])
    nodes={c for v in groups.values() for c in v}
    assert len(groups)==15 and len(nodes)==156
    data={(tuple(r["cell"]),r["year"]):presence(r) for r in read("bbs_cell_incidences.json.gz")["rows"]}
    rows=[]
    for b,cells in sorted(groups.items()):
        for a,c in combinations(sorted(cells),2):
            z=direction(a,c,lookup)
            if z["km"]>600:continue
            for y in (2023,2024,2025):
                x,j=data[a,y],data[c,y]
                lo,hi=(similarity(x[g],j[g]) for g in ("low","high"))
                assert lo is not None and hi is not None
                rows.append(dict(a=a,b=c,block=b,year=y,low=lo,high=hi,difference=lo-hi,**z))
    assert len(rows)%3==0
    return rows

def endpoint_fit(rows,fields,target):
    # Spatial block endpoint FE, equal total weight per block. Endpoint
    # projections are repeated within each annual fit, no shared endpoints
    # across blocks. Obtain cluster scores for cross-year covariance.
    groups=defaultdict(list)
    for r in rows:groups[r["block"]].append(r)
    keys=sorted(groups);A=[];Y=[]
    for k in keys:
        rs=groups[k]
        nodes=sorted({r[c] for r in rs for c in ("a","b")})
        ix={c:i for i,c in enumerate(nodes)}
        D=np.zeros((len(rs),len(nodes)))
        for i,r in enumerate(rs):
            for c in ("a","b"):D[i,ix[r[c]]]=1
        X=np.array([[r[f] for f in fields]+[r[target]] for r in rs],float)
        X-=D@np.linalg.lstsq(D,X,rcond=1e-10)[0]
        assert np.max(np.abs(D.T@X))<1e-7
        X/=np.sqrt(len(rs))
        A.append(X[:,:-1]);Y.append(X[:,-1])
    X=np.vstack(A);y=np.concatenate(Y);norm=np.linalg.norm(X,axis=0)
    if np.min(norm)<1e-9:return None
    Z=X/norm
    if np.linalg.matrix_rank(Z,tol=1e-8)<len(fields):return None
    gram=np.array([(a/norm).T@(a/norm) for a in A]);xy=np.array([(a/norm).T@b for a,b in zip(A,Y)])
    inv=np.linalg.inv(gram.sum(axis=0));beta=inv@xy.sum(axis=0)
    score=(xy-np.einsum("bij,j->bi",gram,beta))@inv.T
    return beta/norm,score/norm,keys,gram,inv,norm

def bbs_model(lookup=None):
    rows=bbs_rows(lookup)
    one=[r for r in rows if r["year"]==2023]
    # At least 8 independent regions with >= one cycle after endpoint FE;
    # stronger information gate for each particular coefficient below.
    designs={"distance":DIST}
    if lookup is not None:designs["rail_orientation"]=DIST+ALIGN+tuple("dist_align_"+c for c in CATS)
    result={"pairs":len(one),"blocks":len({r["block"] for r in one}),
        "distance_km_quantiles":np.quantile([r["km"] for r in one],[0,.25,.5,.75,1]).tolist(),"effects":{}}
    for name,fields in designs.items():
        z={}
        contrasts={"distance_per_doubling":{"log_dist":math.log(2)}}
        if lookup is not None and name=="rail_orientation":
            contrasts.update(active_alignment={ALIGN[0]:1.},inactive_alignment={ALIGN[1]:1.},
               alignment_status_difference={ALIGN[0]:1.,ALIGN[1]:-1.},
               active_decay_interaction={"dist_align_"+CATS[0]:math.log(2)},
               inactive_decay_interaction={"dist_align_"+CATS[1]:math.log(2)},
               decay_interaction_status_difference={"dist_align_"+CATS[0]:math.log(2),"dist_align_"+CATS[1]:-math.log(2)})
        for target in ("low","high","difference"):
            runs=[endpoint_fit([r for r in rows if r["year"]==y],fields,target) for y in (2023,2024,2025)]
            if any(r is None for r in runs):z[target]={"status":"rank deficient"};continue
            out={}
            for term,w in contrasts.items():
                c=np.array([w.get(f,0.) for f in fields])
                v=np.array([c@r[0] for r in runs])
                s=np.stack([r[1]@c for r in runs]);keys=runs[0][2]
                assert all(r[2]==keys for r in runs)
                info=[]
                for r in runs:
                    cc=c/r[5];q=r[4]@cc
                    lev=np.einsum("i,bij,j->b",q,r[3],q)/float(cc@q)
                    assert abs(lev.sum()-1)<1e-8
                    info.append((int((lev>1e-8).sum()),float(1/(lev@lev))))
                if min(x[0] for x in info)<8:
                    out[term]={"status":"insufficient contrast information","information":info}
                else:out[term]={**summ(v,s,keys),"information":info}
            z[target]=out
        result["effects"][name]=z
    return result

def run(frame,orientation,out,baseline_only=False):
    if baseline_only:ans={"method":"Fixed 156 BBS cells, all within-block pairs <=600 km, expected two-route Jaccard. Annual endpoint FE, geodesic distance and geographic bearing; no rail orientation in baseline.","bbs":bbs_model()}
    else:
        f=load(frame,FRAME_SHA,"frozen_hwi_537_frame.json")
        q=json.loads(orientation.read_text())
        assert q["frame_sha256"]==FRAME_SHA and q["cells"]==498 and q["maximum_km_replay_error"]<=.010001
        lookup={tuple(r["cell"]):r["status"] for r in q["rows"]}
        ans={"method":"Axial alignment averaged across endpoints: positive along locally predominant mapped rail directions, negative across, zero isotropic or absent, separate coverage/coherence control. Global adjacent pairs are a fixed lattice lag; BBS endpoint FE multi-distance within original blocks, no individual movement. Posthoc, map 2026 vs observations 2023–25.","global":global_model(f,lookup),"bbs":bbs_model(lookup)}
    out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(ans,indent=2,allow_nan=False))
    print("AXIAL_RESULT "+json.dumps(ans,allow_nan=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("frame","orientation","out"):p.add_argument("--"+k,type=Path)
    p.add_argument("--baseline-only",action="store_true")
    with threadpool_limits(limits=1):run(**vars(p.parse_args()))
