"""Direct WorldCover forest-edge density around frozen global rail-km draws.

Compare circles of radius 100/500/1000 m at the original rail centre and
two fixed perpendicular +/-2500 m controls, screened against ALL mapped rail.
WorldCover 2021 is a land-cover map, not vegetation height or train service.
"""
import argparse
from collections import Counter, defaultdict
import gzip
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from pyproj import Transformer
from shapely.geometry import Point, LineString
from shapely.ops import transform, unary_union
import rasterio
from rasterio.windows import Window

import analyze_global_unconditional_railkm_habitat as base
import analyze_global_railkm_context_decomposition as audit
import analyze_global_railkm_local_background as bg
import audit_global_railkm_local_biological_support as bio
import audit_world_railstatus_local_pair_support as geo
import analyze_world_railstatus_local_worldcover as cover

DOCS=Path(__file__).resolve().parents[1]/"docs"/"railway_edges"
CATS=base.CATS
R=(100,500,1000)
STEP=10.
OFFSET=2500.
FOREST=(10,95)
NAT=(20,30,60)
ART=(40,50)
LAND=(10,20,30,40,50,60,90,95,100)
METRICS=("forest_fraction","edge_all","edge_natural","edge_crop_built","edge_excess",
         "natural_excess","crop_built_excess","built_fraction")
TO_GRID=Transformer.from_crs(4326,6933,always_xy=True)

def circles(z,mask,spacing):
    valid=mask & np.isin(z,LAND)
    n=int(valid.sum())
    if n<.95*int(mask.sum()):return None
    f=valid & np.isin(z,FOREST)
    nf=int(f.sum())
    n_nat=int((valid & np.isin(z,NAT)).sum())
    n_art=int((valid & np.isin(z,ART)).sum())
    total=all_edge=nat_edge=art_edge=0
    for a,b,va,vb in ((z[:,:-1],z[:,1:],valid[:,:-1],valid[:,1:]),
                      (z[:-1,:],z[1:,:],valid[:-1,:],valid[1:,:])):
        ok=va & vb
        fa,fb=np.isin(a,FOREST),np.isin(b,FOREST)
        total+=int(ok.sum())
        all_edge+=int((ok & (fa!=fb)).sum())
        nat_edge+=int((ok & ((fa & np.isin(b,NAT)) | (fb & np.isin(a,NAT)))).sum())
        art_edge+=int((ok & ((fa & np.isin(b,ART)) | (fb & np.isin(a,ART)))).sum())
    if not total or n<2:return None
    # Per km^2 of classified land, in a sampled 10m AEQD lattice.
    # A complete shared lattice border contributes 10 m of edge.
    factor=1000./(n*spacing)
    a,b,c=(k*factor for k in (all_edge,nat_edge,art_edge))
    scale=total*factor
    expected=lambda k:scale*2*nf*k/(n*(n-1))
    return dict(valid=n,area_fraction=n/int(mask.sum()),forest_fraction=nf/n,
        edge_all=a,edge_natural=b,edge_crop_built=c,
        edge_excess=a-expected(n-nf),natural_excess=b-expected(n_nat),
        crop_built_excess=c-expected(n_art),built_fraction=float((valid&(z==50)).sum()/n))

def selftest():
    y,x=np.indices((20,20));mask=np.ones(x.shape,bool)
    a=circles(np.where(x<10,10,30),mask,10)
    b=circles(np.where((x+y)%2==0,10,30),mask,10)
    assert a["forest_fraction"]==b["forest_fraction"]==.5
    assert abs(a["edge_all"]-5)<1e-12 and abs(b["edge_all"]-190)<1e-12
    assert a["edge_excess"]<0<b["edge_excess"]
    assert a["edge_crop_built"]==b["edge_crop_built"]==0
    assert circles(np.zeros(x.shape,int),mask,10) is None
    assert circles(np.full(x.shape,80),mask,10) is None
    print("same-cover different-configuration and missing/water tests PASS",flush=True)

def geometry(args):
    original=audit.load(args.sample);audit.validate(original)
    previous=bio.read_bg(args.background)
    status=json.loads(args.status.read_text())
    paths=base.validate_files(args.rail_dir,json.loads(args.census.read_text()))
    lengths,census=base.census(paths,status)
    if census!=original["length_census"]:raise ValueError("Length census changed")
    source=base.draw(paths,lengths)
    lookup={(r["status_class"],r["draw"]):r for r in original["rows"]}
    old={(r["status_class"],r["draw"]):r for r in previous["rows"]}
    eligible=[];windows=[]
    for r in source:
        k=r["status_class"],r["draw"]
        q=lookup[k]
        for field in ("block1000","point_state","geometry_status","whole_surface"):
            assert r[field]==q[field],field
        if q.get("measurement") is None:continue
        assert r["coords"] is not None and old[k]["measurement"]==q["measurement"]
        r["site_id"]=r["draw"]+512*(r["status_class"]==CATS[1])
        lon,lat=r["coords"][4]
        windows.append(dict(draw=r["site_id"],lon=lon,lat=lat,eligible_surface=True))
        eligible.append(r)
    assert len(eligible)==985
    local,qa=geo.local_geometry(paths,windows)
    print(json.dumps(dict(geometry_census=qa)),flush=True)
    old_count=Counter();excluded=defaultdict(Counter);selected=[]
    for r in eligible:
        c=r["status_class"];k=c,r["draw"]
        lines=local.get(r["site_id"],[])
        if lines:
            pos,reason=bg.controls(r,lines)
            assert (pos is not None)==(old[k].get("controls") is not None)
            old_count[c]+=pos is not None
        elif old[k].get("controls") is not None:raise ValueError("Old control support changed")
        if not lines:
            excluded[c]["no_local_geometry"]+=1;continue
        lon,lat=r["coords"][4]
        f=Transformer.from_crs(4326,f"+proj=aeqd +lat_0={lat} +lon_0={lon} +datum=WGS84 +units=m +no_defs",always_xy=True)
        inv=Transformer.from_crs(f.target_crs,4326,always_xy=True)
        x,y=f.transform(*r["coords"][-1]);d=math.hypot(x,y)
        assert abs(d-150)<1e-5
        ux,uy=x/d,y/d
        rails=unary_union([transform(f.transform,g) for _,g in lines])
        if rails.is_empty or rails.distance(Point(0,0))>2:
            excluded[c]["rail_centre_not_replayed"]+=1;continue
        centres=[(0.,0.),(-OFFSET*ux,-OFFSET*uy),(OFFSET*ux,OFFSET*uy)]
        distance=[rails.distance(Point(*p)) for p in centres[1:]]
        if min(distance)<1100:
            excluded[c]["control_circle_rail_clearance"]+=1;continue
        xx,yy=TO_GRID.transform(lon,lat)
        cell=(int(math.floor((xx+17400000)/200000)),int(math.floor((yy+7400000)/200000)))
        selected.append(dict(status_class=c,draw=r["draw"],block1000=r["block1000"],
                             cell=cell,centres=centres,inv=inv,control_distance=distance))
    assert old_count==dict(zip(CATS,(403,435))),old_count
    print(json.dumps(dict(old_control_replay=dict(old_count),
        selected=dict(Counter(r["status_class"] for r in selected)),
        exclusions={k:dict(v) for k,v in excluded.items()})),flush=True)
    return selected,{k:dict(v) for k,v in excluded.items()},original,previous

def raster(tiles,inv,cx,cy):
    q=np.arange(-1000+STEP/2,1000,STEP)
    x,y=np.meshgrid(q,q)
    lon,lat=inv.transform(x+cx,y+cy)
    mask=x*x+y*y<=1000**2
    out=np.zeros(x.shape,np.uint8)
    if not (np.isfinite(lon[mask]).all() and np.isfinite(lat[mask]).all()):raise ValueError("coordinate domain")
    # Sample the original 10m classification on a common local metric lattice.
    west=np.floor(lon/3).astype(int)*3
    south=np.floor(lat/3).astype(int)*3
    for s,w in sorted(set(zip(south[mask],west[mask]))):
        ok=mask&(south==s)&(west==w)
        key=cover.PREFIX+"ESA_WorldCover_10m_2021_v200_"+cover.tile_name(int(s),int(w))+"_Map.tif"
        ds=tiles.open(int(s),int(w),key)
        col=np.floor((lon[ok]-ds.transform.c)/ds.transform.a).astype(int)
        row=np.floor((lat[ok]-ds.transform.f)/ds.transform.e).astype(int)
        if (row<0).any() or (row>=ds.height).any() or (col<0).any() or (col>=ds.width).any():
            raise ValueError("tile pixel bounds")
        r0,c0=int(row.min()),int(col.min())
        a=ds.read(1,window=Window(c0,r0,int(col.max())-c0+1,int(row.max())-r0+1),masked=True)
        out[ok]=a.filled(0)[row-r0,col-c0]
    if not np.isin(out[mask],[0,*cover.CLASS]).all():raise ValueError("unknown cover class")
    return {str(r):circles(out,x*x+y*y<=r*r,STEP) for r in R}

def summary(rows):
    groups={c:[r for r in rows if r["status_class"]==c] for c in CATS}
    blocks={c:defaultdict(list) for c in CATS}
    for c,rr in groups.items():
        for r in rr:blocks[c][tuple(r["block1000"])].append(r)
    a,b=(blocks[c] for c in CATS)
    shared=sorted(set(a)&set(b))
    w=np.array([min(len(a[k]),len(b[k])) for k in shared],float)
    n=[len(groups[c]) for c in CATS];G=[len(blocks[c]) for c in CATS]
    qa=dict(n=n,blocks=G,shared_blocks=len(shared),overlap_equivalents=int(w.sum()))
    if min(n)<100 or min(G)<20:return dict(support=qa,status="insufficient_support")
    # Paired local excess by status; both controls equally weighted.
    rng=np.random.default_rng(20261204)
    allblocks=sorted(set(a)|set(b));index={k:i for i,k in enumerate(allblocks)}
    cnt=np.zeros((len(allblocks),2));vals=np.zeros((len(allblocks),2,len(R),len(METRICS),3))
    for j,c in enumerate(CATS):
        for r in groups[c]:
            i=index[tuple(r["block1000"])];cnt[i,j]+=1
            for u,rad in enumerate(R):
                for v,m in enumerate(METRICS):
                    x,y,z=[r["measurements"][k][str(rad)][m] for k in range(3)]
                    vals[i,j,u,v]+=np.array([x,(y+z)/2,x-(y+z)/2])
    ix=rng.integers(0,len(allblocks),size=(3999,len(allblocks)))
    # Bootstrap counts, not raw pixel edges; avoid pseudoreplication.
    draws=np.stack([np.bincount(k,minlength=len(allblocks)) for k in ix])
    totals=np.einsum("bi,ijuvk->bjuvk",draws,vals,optimize=True)
    den=draws@cnt
    boot=np.divide(totals,den[:,:,None,None,None],out=np.full_like(totals,np.nan),where=den[:,:,None,None,None]>0)
    mu=vals.sum(axis=0)/cnt.sum(axis=0)[:,None,None,None]
    results={}
    for u,rad in enumerate(R):
        results[str(rad)]={}
        for v,m in enumerate(METRICS):
            estimates={}
            for k,role in enumerate(("rail","control","excess")):
                z=mu[:,u,v,k];bb=boot[:,:,u,v,k]
                estimates[role]=dict(means=z.tolist(),intervals=np.nanquantile(bb,[.025,.975],axis=0).T.tolist(),
                    difference=float(z[0]-z[1]),interval95=np.nanquantile(bb[:,0]-bb[:,1],[.025,.975]).tolist())
            results[str(rad)][m]=estimates
    overlap=None
    if len(shared)>=20 and w.sum()>=100:
        jj=np.array([index[k] for k in shared]);d=vals[jj,0]/cnt[jj,0,None,None,None]-vals[jj,1]/cnt[jj,1,None,None,None]
        jjboot=rng.integers(0,len(shared),size=(3999,len(shared)))
        wb=w[jjboot]
        overlap={}
        for u,rad in enumerate(R):
            overlap[str(rad)]={}
            for v,m in enumerate(METRICS):
                x=d[:,u,v,2]
                bb=(wb*x[jjboot]).sum(axis=1)/wb.sum(axis=1)
                overlap[str(rad)][m]=dict(difference=float(w@x/w.sum()),interval95=np.quantile(bb,[.025,.975]).tolist())
    return dict(support=qa,status="estimated",results=results,shared_block_excess=overlap)

def overlap_audit(rows):
    # A circle sample within a grid cell is NOT a measurement at its boundary.
    by=defaultdict(set)
    for r in rows:by[tuple(r["cell"])].add(r["status_class"])
    frame=json.loads(gzip.decompress((DOCS/"bbs_landscape_frame.json.gz").read_bytes()))["rows"]
    one=[r for r in frame if r["year"]==2023]
    a=[r for r in one if all(tuple(c) in by for c in r["edge"])]
    b=[r for r in one if all(set(CATS)<=by[tuple(c)] for c in r["edge"])]
    def n(rs):
        blocks=defaultdict(set)
        for r in rs:blocks[tuple(r["block"])].add(r["cross_active_normal"])
        return dict(boundaries=len(rs),blocks=len(blocks),active_varying=sum(len(x)>1 for x in blocks.values()))
    return dict(cells=len(by),both_endpoints_any=n(a),both_endpoints_both_status=n(b),
                note="Sample represents rail-km population, not specifically boundary crossings. No HWI regression from sparse cell proxies.")

def main():
    p=argparse.ArgumentParser()
    for k in ("rail-dir","census","status","sample","background","out"):p.add_argument("--"+k,type=Path)
    p.add_argument("--self-test",action="store_true")
    args=p.parse_args();selftest()
    if args.self_test:return
    selected,excluded,orig,old=geometry(args)
    tiles=cover.Tiles();rows=[];fail=defaultdict(Counter)
    # Fixed geometry only, no outcome-based substitutions.
    try:
        with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR",GDAL_HTTP_TIMEOUT="45",
                          GDAL_HTTP_MAX_RETRY="1",CPL_VSIL_CURL_ALLOWED_EXTENSIONS=".tif"):
            for i,r in enumerate(selected):
                try:
                    m=[raster(tiles,r["inv"],*p) for p in r["centres"]]
                    if any(v is None for x in m for v in x.values()):
                        fail[r["status_class"]]["insufficient_land_pixels"]+=1;continue
                    rows.append(dict(status_class=r["status_class"],draw=r["draw"],block1000=r["block1000"],
                        cell=r["cell"],control_distance=r["control_distance"],measurements=m))
                except (rasterio.errors.RasterioError,ValueError,RuntimeError) as e:
                    fail[r["status_class"]][type(e).__name__+":"+str(e)[:80]]+=1
                if (i+1)%50==0:print(json.dumps(dict(processed=i+1,complete=len(rows))),flush=True)
    finally:tiles.close()
    old_receipts={**orig["tile_receipts"],**old["tile_receipts"]}
    shared=set(old_receipts)&set(tiles.receipts)
    for k in shared:
        for attr in ("bytes","etag","last_modified"):
            assert tiles.receipts[k][attr]==old_receipts[k][attr],(k,attr)
    out=dict(version="railkm-worldcover-local-circle-configuration-v1",primary="radius100 edge_excess: active-minus-inactive rail-minus-control",
        geometry_exclusions=excluded,raster_failures={k:dict(v) for k,v in fail.items()},
        n_tiles=len(tiles.receipts),n_shared_receipts=len(shared),summary=summary(rows),
        hwi_overlap=overlap_audit(rows),rows=rows,tile_receipts=tiles.receipts,
        limits=["2021 land cover vs 2026 mapped rail flags; not causal, not operation history",
                "Fixed complete three-circle support, controls >=100m clearance outside largest circle, not road-free",
                "Uniform 10m local metric sampling of native WorldCover classes; length estimates depend on lattice",
                "Adjacency excess subtracts random spatial mixing with same class counts, not a forest-area regression",
                "No actual bird movement and no sparse-proxy HWI regression"])
    args.out.parent.mkdir(parents=True,exist_ok=True)
    args.out.write_text(json.dumps(out,allow_nan=False))
    print(json.dumps({k:v for k,v in out.items() if k not in ("rows","tile_receipts","summary")}),flush=True)
    z=out["summary"]
    print(json.dumps(dict(final_support=z["support"],status=z["status"],primary_profiles={
        rad:{m:z["results"][rad][m]["excess"] for m in ("edge_all","edge_natural","edge_crop_built","edge_excess","natural_excess","crop_built_excess","forest_fraction","built_fraction")}
        for rad in z.get("results",{})},shared_block_excess=z.get("shared_block_excess")),allow_nan=False),flush=True)

if __name__=="__main__":main()
