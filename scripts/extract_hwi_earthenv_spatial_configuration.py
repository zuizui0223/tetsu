"""Extract spatial configuration from original EarthEnv land-cover layers.

Historical consensus map, not contemporary 10-m rail-verge geometry.
Frozen 200-km EPSG:6933 frame, 2-km primary grid, 1/5-km sensitivities.
"""
import argparse
from collections import Counter
from contextlib import ExitStack
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
from pyproj import Transformer
import rasterio
from rasterio.windows import Window
from scipy.ndimage import label

DOCS = Path(__file__).resolve().parents[1] / "docs" / "railway_edges"
CLASSES = (1,2,3,4,10,12)
SHA256 = {
    1:"52d51ccd528c6da54fea4d73b5be67c99b77da6bd0ef0061f3e79dda1bf36315",
    2:"1917bcc1e42c3aefbceaa0cee6c1a4521f346a020c6fe2732e6abd04bd16144c",
    3:"88fddd809442e005e5edfa08ff48792e6f54997b3ebd7d254461a6145d4f7779",
    4:"b5f3ad3cf9175d64bf23807710f51e6200e09e649bf357a8f28881ff46daa5aa",
}
FRAME_BLOB = "886c81db3b174ecbdbb83b19625fea49bda10c2c"
TRANSFORMER = Transformer.from_crs(6933,4326,always_xy=True)


def spatial_metrics(tree, valid, spacing_km, threshold=0.5):
    """All edges and patches are internal to a cell; invalid neighbours omitted."""
    assert tree.shape==valid.shape and tree.ndim==2
    n=int(valid.sum())
    f=valid & (tree>=threshold)
    nf=int(f.sum())
    if n<2:return None
    total=changed=0
    for a,b,va,vb in ((f[:,:-1],f[:,1:],valid[:,:-1],valid[:,1:]),
                      (f[:-1,:],f[1:,:],valid[:-1,:],valid[1:,:])):
        pair=va & vb
        total+=int(pair.sum())
        changed+=int((pair & (a!=b)).sum())
    if total==0:return None
    expected=2*nf*(n-nf)/(n*(n-1))
    observed=changed/total
    patch,count=label(f,structure=np.array([[0,1,0],[1,1,1],[0,1,0]]))
    size=np.bincount(patch.ravel())[1:]
    assert int(size.sum())==nf and len(size)==count
    return dict(valid=n,valid_fraction=n/valid.size,forest=nf,forest_fraction=nf/n,
        mean_tree_consensus=float(tree[valid].mean()),adjacent_valid=total,
        adjacent_different=changed,edge_fraction=observed,expected_random_edge=expected,
        edge_excess=observed-expected,
        edge_ratio=observed/expected if 0.05<=nf/n<=0.95 and expected>0 else None,
        projected_edge_km_per_km2=changed/(n*spacing_km),
        forest_patch_count=int(count),
        largest_patch_fraction_of_forest=float(size.max()/nf) if nf else None,
        largest_patch_fraction_of_valid=float(size.max()/n) if nf else 0.)


def coarse(tree,valid,k):
    n=tree.shape[0]//k
    assert tree.shape==(n*k,n*k)
    count=valid.reshape(n,k,n,k).sum(axis=(1,3))
    sums=np.where(valid,tree,0).reshape(n,k,n,k).sum(axis=(1,3))
    mean=np.divide(sums,count,out=np.zeros_like(sums),where=count>0)
    return mean,count>=0.75*k*k


def validate(ds):
    r=ds[0]
    assert r.shape==(17520,43200) and r.crs.to_epsg()==4326 and r.count==1
    assert np.allclose(tuple(r.bounds),[-180,-56,180,90],atol=1e-5,rtol=0)
    assert np.allclose([r.transform.a,r.transform.e],[1/120,-1/120],atol=1e-9,rtol=0)
    for d in ds:
        assert d.shape==r.shape and d.crs==r.crs and d.transform==r.transform
        assert d.count==1 and d.dtypes[0]=="uint8"


def sample_cell(ds,cell):
    # Fixed equal-area grid origin matching the archived BBS reconstruction.
    ix,iy=cell
    xs=-17400000+200000*ix+(np.arange(200)+.5)*1000
    ys=-7400000+200000*iy+(np.arange(200)+.5)*1000
    lon,_=TRANSFORMER.transform(xs,np.zeros_like(xs))
    _,lat=TRANSFORMER.transform(np.zeros_like(ys),ys)
    r=ds[0]
    cx=np.floor((lon-r.transform.c)/r.transform.a)
    cy=np.floor((lat-r.transform.f)/r.transform.e)
    # PROJ normalizes longitude beyond ±180; reject projected positions
    # outside the source domain before accepting their wrapped inverse.
    forward=Transformer.from_crs(4326,6933,always_xy=True)
    xmin,_=forward.transform(-180,0)
    xmax,_=forward.transform(180,0)
    _,ymin=forward.transform(0,-56)
    _,ymax=forward.transform(0,90)
    vx=np.isfinite(cx)&(cx>=0)&(cx<r.width)&(xs>=xmin)&(xs<xmax)
    vy=np.isfinite(cy)&(cy>=0)&(cy<r.height)&(ys>=ymin)&(ys<ymax)
    valid=vy[:,None]&vx[None,:]
    tree=np.zeros((200,200),float)
    if not valid.any():return tree,valid
    c=np.where(vx,cx,0).astype(int);a=np.where(vy,cy,0).astype(int)
    c0,c1=c[vx].min(),c[vx].max()
    a0,a1=a[vy].min(),a[vy].max()
    c=np.clip(c,c0,c1)-c0;a=np.clip(a,a0,a1)-a0
    window=Window(int(c0),int(a0),int(c1-c0+1),int(a1-a0+1))
    vals=[]
    for d in ds:
        raw=d.read(1,window=window,masked=True)
        v=np.asarray(raw.data)[np.ix_(a,c)]
        m=np.ma.getmaskarray(raw)[np.ix_(a,c)]
        valid &= ~m
        vals.append(v.astype(np.int16))
    v=np.stack(vals)
    if np.any((v<0)|(v>100),where=np.broadcast_to(valid,v.shape)):raise ValueError("Source range")
    trees=v[:4].sum(axis=0)
    if np.any((trees>104)&valid):raise ValueError("Tree consensus rounding tolerance")
    # Remove majority water or ice, rather than treating coastline as a forest edge.
    valid &= (v[4]+v[5]<50)
    tree=np.minimum(trees,100)/100
    return tree,valid


def run(src,out):
    paths={i:src/f"consensus_full_class_{i}.tif" for i in CLASSES}
    sha={}
    for i,p in paths.items():
        with p.open("rb") as f:sha[i]=hashlib.file_digest(f,"sha256").hexdigest()
    for k,v in SHA256.items():assert sha[k]==v,(k,sha[k])
    frame=(DOCS/"bbs_landscape_frame.json.gz").read_bytes()
    assert hashlib.sha1(f"blob {len(frame)}\0".encode()+frame).hexdigest()==FRAME_BLOB
    rows=json.loads(gzip.decompress(frame))["rows"]
    assert len(rows)==1611
    cells=sorted({tuple(c) for r in rows for c in r["edge"]})
    results=[]
    with ExitStack() as stack:
        ds=[stack.enter_context(rasterio.open(paths[i])) for i in CLASSES]
        validate(ds)
        for cell in cells:
            tree,valid=sample_cell(ds,cell)
            summaries={}
            for k in (1,2,5):
                a,b=coarse(tree,valid,k)
                for threshold in ((.3,.5,.7) if k==2 else (.5,)):
                    summaries[f"k{k}_t{int(threshold*100)}"]=spatial_metrics(a,b,k,threshold)
            results.append(dict(cell=cell,metrics=summaries))
            if len(results)%50==0:print(f"{len(results)}/{len(cells)} cells",flush=True)
    out.parent.mkdir(parents=True,exist_ok=True)
    out.write_text(json.dumps(dict(source="EarthEnv full consensus 30 arcsec (historical)",
        source_sha256=sha,frame_blob=FRAME_BLOB,grid="EPSG:6933 fixed 200 km",
        method="1-km centre samples of native pixels, aggregate to 2/5 km; 75% valid within subcell; water+ice consensus >=50 masked; tree-dominated threshold 50%; four-neighbour adjacency; projected length is grid-dependent.",
        n_cells=len(cells),rows=results),indent=2,allow_nan=False))
    print(json.dumps(dict(n_cells=len(cells),primary_usable=sum(
        r["metrics"]["k2_t50"] is not None and r["metrics"]["k2_t50"]["valid_fraction"]>=.5
        for r in results))),flush=True)


def selftest():
    # Same 50% forest; arrangement is the only difference.
    y,x=np.indices((20,20))
    clump=x<10;checker=(x+y)%2==0;v=np.ones((20,20),bool)
    a=spatial_metrics(clump.astype(float),v,2)
    b=spatial_metrics(checker.astype(float),v,2)
    assert a["forest_fraction"]==b["forest_fraction"]==.5
    assert a["adjacent_different"]==20 and b["adjacent_different"]==760
    assert a["forest_patch_count"]==1 and b["forest_patch_count"]==200
    assert a["largest_patch_fraction_of_forest"]==1
    assert b["largest_patch_fraction_of_forest"]==.005
    assert a["edge_excess"]<0<b["edge_excess"]
    # Invalid boundaries are not counted as nonforest.
    v[:,10:]=False
    c=spatial_metrics(clump.astype(float),v,2)
    assert c["adjacent_different"]==0 and c["forest_fraction"]==1
    t,w=coarse(np.ones((4,4)),np.ones((4,4),bool),2)
    assert t.shape==(2,2) and (t==1).all() and w.all()
    print("Spatial configuration synthetic tests PASS",flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source-dir",type=Path)
    p.add_argument("--output",type=Path)
    p.add_argument("--selftest",action="store_true")
    a=p.parse_args()
    selftest()
    if not a.selftest:
        assert a.source_dir and a.output
        run(a.source_dir,a.output)
