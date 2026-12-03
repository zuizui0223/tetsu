"""Replay BBS fixed-geography species/family deletions and random-removal diagnostics.

Uses archived incidences and the audited species list in the saved JSON.
The latter encodes the previous AVONET/territoriality joins; this script
does not independently re-establish those joins.
Run: python scripts/analyze_bbs_hwi_species_influence.py
"""
import json
import hashlib
import numpy as np
from collections import Counter
from scipy.stats import t
from threadpoolctl import threadpool_limits
from analyze_bbs_rail_validation import read, presence, key
from build_bbs_rail_validation import DOCS, CONTEXT, CROSS

PRIMARY=DOCS/"bbs_hwi_species_influence_results.json"
RANDOM=DOCS/"bbs_hwi_random_species_removal_results.json"


def blob(path):
    b=path.read_bytes()
    return hashlib.sha1(f"blob {len(b)}\0".encode()+b).hexdigest()


def weights(rows):
    x=np.array([[r[k] for k in CROSS+CONTEXT] for r in rows],float)
    groups={}
    for i,r in enumerate(rows):
        groups.setdefault((tuple(r["block"]),r["year"]),[]).append(i)
    z=x.copy()
    for ix in groups.values():
        z[ix]=(x[ix]-x[ix].mean(axis=0))/np.sqrt(len(ix))
    c=z[:,2:]; a=z[:,:2]
    u=a-c@np.linalg.lstsq(c,a,rcond=1e-9)[0]
    assert np.linalg.matrix_rank(u,tol=1e-9)==2
    w=u@np.linalg.solve(u.T@u,[1.,-1.])
    for ix in groups.values():
        w[ix]=(w[ix]-w[ix].mean())/np.sqrt(len(ix))
    return w


def panel(frame,detection,meta,min_species):
    rows=[]; arrays=[]
    names=list(meta); idx={s:i for i,s in enumerate(names)}
    low=np.array([meta[s]["g"]=="low" for s in names])
    for r in frame:
        e,y=key(r["edge"]),r["year"]
        if not all((c,y) in detection for c in e):continue
        a,b=(detection[c,y] for c in e)
        p=np.zeros(len(names));q=p.copy()
        for s,v in a.items():
            if s in idx:p[idx[s]]=v
        for s,v in b.items():
            if s in idx:q[idx[s]]=v
        sh=p*q;un=p+q-sh
        if any(min((p[g]>0).sum(),(q[g]>0).sum())<min_species or un[g].sum()<=0
               for g in (low,~low)):continue
        rows.append(r);arrays.append((sh,un))
    counts=Counter(key(r["edge"]) for r in rows)
    ix=[i for i,r in enumerate(rows) if counts[key(r["edge"])]==3]
    rows=[rows[i] for i in ix]
    sh,un=np.array([arrays[i] for i in ix]).transpose(1,0,2)
    return rows,names,low,sh,un


def run():
    saved=json.loads(PRIMARY.read_text())
    rnd=json.loads(RANDOM.read_text())
    assert blob(PRIMARY)==rnd["input_sha"]
    for k,f in (("frame","bbs_landscape_frame.json.gz"),("counts","bbs_cell_incidences.json.gz")):
        assert blob(DOCS/f)==saved["input_sha"][k]
    frame=read("bbs_landscape_frame.json.gz")["rows"]
    detection={(tuple(r["cell"]),r["year"]):{
        s:p for v in presence(r).values() for s,p in v.items()}
        for r in read("bbs_cell_incidences.json.gz")["rows"]}
    state=20261204
    def rng():
        nonlocal state
        state^=(state<<13)&0xffffffff
        state^=state>>17
        state^=(state<<5)&0xffffffff
        return state/4294967296
    def same(a,b):
        np.testing.assert_allclose(a,b,atol=1e-8,rtol=0)
    result={}
    for label in ("all","non_yearround"):
        prev=saved[label]
        meta={v["species"]:v for v in prev["species"]}
        rows,names,low,sh,un=panel(frame,detection,meta,0 if label=="all" else 2)
        idx={s:i for i,s in enumerate(names)}
        assert len(rows)==prev["rows"]
        w=weights(rows)
        def outcome(remove=()):
            keep=np.ones(len(names),bool)
            for s in remove:keep[idx[s]]=False
            a,b=low&keep,~low&keep
            u,v=un[:,a].sum(axis=1),un[:,b].sum(axis=1)
            if min(u.min(),v.min())<1e-10:return None
            return sh[:,a].sum(axis=1)/u-sh[:,b].sum(axis=1)/v
        def effect(remove=()):
            y=outcome(remove)
            return None if y is None else float(w@y)
        base=effect();same(base,prev["baseline"][0])
        contribution=w@(sh/np.where(low[None,:],un[:,low].sum(axis=1)[:,None],
                                                    un[:,~low].sum(axis=1)[:,None])
                         *np.where(low,1,-1)[None,:])
        same(contribution.sum(),base)
        for s in prev["species"]:
            same(contribution[idx[s["species"]]],s["contribution"])
            same(effect([s["species"]]),s["estimate"])
        for f in prev["families"]:same(effect(f["species"]),f["estimate"])
        for v in prev["selected_cumulative_removals"].values():
            same(effect(v["species"]),v["estimate"])
        # Match random draws using exact JS xorshift32 and sorted low-HWI names.
        pool=sorted(s for s in names if meta[s]["g"]=="low")
        # Vectorized subtraction of low-guild shared and union components.
        A=sh[:,low].sum(axis=1); U=un[:,low].sum(axis=1)
        H=sh[:,~low].sum(axis=1)/un[:,~low].sum(axis=1)
        summary={}
        for k in (1,3,5,10):
            draws=[]
            for _ in range(4999):
                ids=set()
                while len(ids)<k:ids.add(int(rng()*len(pool)))
                ix=[idx[pool[i]] for i in ids]
                den=U-un[:,ix].sum(axis=1)
                if (den<1e-10).any():continue
                draws.append(float(w@((A-sh[:,ix].sum(axis=1))/den-H)))
            q=rnd[label]["random_removal"][str(k)]
            assert len(draws)==q["valid"]
            assert sum(v>0 for v in draws)==q["positive"]
            same(np.quantile(draws,[.025,.5,.975]),[q["central95"][0],q["median"],q["central95"][1]])
            summary[k]={"valid":len(draws),"positive":sum(v>0 for v in draws)}
        top=rnd[label]["top_species"]
        y0=outcome();y1=outcome([top]);vals=[]
        for b in rnd[label]["block_deletions"]:
            ix=[i for i,r in enumerate(rows) if r["block"]!=b["block"]]
            ww=weights([rows[i] for i in ix])
            same(ww@y0[ix],b["baseline"]);same(ww@y1[ix],b["without_top_species"])
            vals.append(float(ww@(y1[ix]-y0[ix])))
        delta=float(w@(y1-y0));a=np.array(vals)
        se=np.sqrt((len(a)-1)*np.mean((a-a.mean())**2))
        result[label]=dict(baseline=base,random_removal=summary,
                           top_species=top,delta=delta,
                           interval=[delta-t.ppf(.975,len(a)-1)*se,delta+t.ppf(.975,len(a)-1)*se])
    print(json.dumps(result,indent=2,allow_nan=False))

if __name__=="__main__":
    with threadpool_limits(limits=1):run()
