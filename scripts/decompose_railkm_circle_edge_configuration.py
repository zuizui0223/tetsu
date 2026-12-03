"""Replay paired circle estimates and decompose observed edge into composition
opportunity and deviation from random spatial mixing. Posthoc diagnostic.
"""
import argparse
import gzip
import hashlib
import json
import zipfile
from collections import defaultdict,Counter
from pathlib import Path
import numpy as np

DOCS=Path(__file__).resolve().parents[1]/"docs"/"railway_edges"
SHA="4bf477257c28aeb5a973b1cd7fe9fde81aa8826892f6684da2bbc706f1e48f7f"
CATS=("active_normal","inactive_normal")
R=("100","500","1000")
TYPES={"all":("edge_all","edge_excess"),"natural":("edge_natural","natural_excess"),
       "crop_built":("edge_crop_built","crop_built_excess")}
def main(src,out):
    assert hashlib.sha256(src.read_bytes()).hexdigest()==SHA
    with zipfile.ZipFile(src) as z:
        names=[n for n in z.namelist() if n.rsplit("/",1)[-1]=="railkm_worldcover_circles.json"]
        assert len(names)==1
        d=json.loads(z.read(names[0]))
    assert d["version"]=="railkm-worldcover-local-circle-configuration-v1"
    rows=d["rows"]
    assert Counter(r["status_class"] for r in rows)==dict(zip(CATS,(241,283)))
    assert len({(r["status_class"],r["draw"]) for r in rows})==524
    blocks=sorted({tuple(r["block1000"]) for r in rows})
    idx={b:i for i,b in enumerate(blocks)}
    N=np.zeros((len(blocks),2))
    V=np.zeros((len(blocks),2,3,3,3))
    for r in rows:
        i=idx[tuple(r["block1000"])];j=CATS.index(r["status_class"])
        N[i,j]+=1
        for u,rad in enumerate(R):
            for v,(raw,residual) in enumerate(TYPES.values()):
                w=np.array([[m[rad][raw],m[rad][residual]] for m in r["measurements"]])
                x=w[0]-w[1:].mean(axis=0)
                V[i,j,u,v]+=np.array([x[0],x[0]-x[1],x[1]])
    rng=np.random.default_rng(20261204)
    ix=rng.integers(0,len(blocks),size=(3999,len(blocks)))
    draw=np.stack([np.bincount(k,minlength=len(blocks)) for k in ix])
    D=draw@N
    B=np.einsum("bi,ijuvk->bjuvk",draw,V,optimize=True)/D[:,:,None,None,None]
    mu=V.sum(axis=0)/N.sum(axis=0)[:,None,None,None]
    diff=mu[0]-mu[1]
    B=B[:,0]-B[:,1]
    common=np.flatnonzero((N>0).all(axis=1))
    assert len(common)==50
    w=N[common].min(axis=1)
    assert int(w.sum())==119
    delta=V[common,0]/N[common,0,None,None,None]-V[common,1]/N[common,1,None,None,None]
    jj=rng.integers(0,len(common),size=(3999,len(common)))
    wb=w[jj]
    DD=(wb[:,:,None,None,None]*delta[jj]).sum(axis=1)/wb.sum(axis=1)[:,None,None,None]
    dd=np.einsum("i,iuvk->uvk",w,delta)/w.sum()
    result={}
    for u,rad in enumerate(R):
        result[rad]={}
        for v,(kind,(raw,residual)) in enumerate(TYPES.items()):
            point=diff[u,v]
            assert abs(point[0]-point[1]-point[2])<1e-9
            for k,m in [(0,raw),(2,residual)]:
                assert abs(point[k]-d["summary"]["results"][rad][m]["excess"]["difference"])<1e-9
                assert abs(dd[u,v,k]-d["summary"]["shared_block_excess"][rad][m]["difference"])<1e-9
            result[rad][kind]={mode:{label:{"estimate":float(x[k]),"interval95":np.quantile(b[:,k],[.025,.975]).tolist()}
                for k,label in enumerate(("observed","composition_opportunity","configuration_residual"))}
                for mode,x,b in (("draw_weighted",point,B[:,u,v]),("shared_block",dd[u,v],DD[:,u,v]))}
    # Correct previous audit: defaultdict indexing inserted absent cells.
    by=defaultdict(set)
    for r in rows:by[tuple(r["cell"])].add(r["status_class"])
    n_observed=len(by)
    assert n_observed<=len(rows)
    f=json.loads(gzip.decompress((DOCS/"bbs_landscape_frame.json.gz").read_bytes()))["rows"]
    one=[r for r in f if r["year"]==2023]
    both=[r for r in one if all(tuple(c) in by for c in r["edge"])]
    bothstatus=[r for r in one if all(set(CATS)<=by.get(tuple(c),set()) for c in r["edge"])]
    assert len(by)==n_observed
    def support(rs):
        b=defaultdict(set)
        for r in rs:b[tuple(r["block"])].add(r["cross_active_normal"])
        return dict(boundaries=len(rs),blocks=len(b),active_varying=sum(len(s)>1 for s in b.values()))
    overlap=dict(observed_cells=n_observed,both_endpoints_any=support(both),
                 both_endpoints_both_status=support(bothstatus))
    ans=dict(source_sha256=SHA,method="Same fixed 524 draws; exact paired identity observed edge = expected under random permutation of class labels + configuration residual. Each component is rail minus mean controls, then active minus inactive. Spatial block bootstrap, same draw seed as original; shared geographic blocks weighted by min counts. Random-mixing reference is not a realistic ecological null or causal mediation. No additional HWI regression.",
        decomposition=result,corrected_overlap=overlap,previous_overlap=d["hwi_overlap"])
    out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(ans,indent=2,allow_nan=False))
    print(json.dumps(ans,allow_nan=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--src",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    main(**vars(p.parse_args()))
