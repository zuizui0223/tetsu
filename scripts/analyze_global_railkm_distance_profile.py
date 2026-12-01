#!/usr/bin/env python3
"""Exact original rail/control pixel profile and central-to-outer attenuation."""
import argparse, collections, json, math, statistics
from pathlib import Path
import numpy as np
from pyproj import Transformer
import rasterio
import analyze_global_unconditional_railkm_habitat as base
import analyze_global_railkm_local_background as bg
import analyze_global_railkm_context_decomposition as audit
import audit_global_railkm_local_biological_support as bio
import analyze_paired_rail_forest_edge as edge
import analyze_world_railstatus_local_worldcover as cover

CATS=base.CATS
OFFSETS=(0,10,50,100,150)
GROUPS={str(k):{k} for k in cover.CLASS}
GROUPS.update(shrub_grass_bare={20,30,60})
def check(a,b):
    if isinstance(a,dict):
        if set(a)!=set(b):raise ValueError("Original classifier fields mismatch")
        for k in a:check(a[k],b[k])
    elif abs(a-b)>1e-12:raise ValueError("Original class estimate mismatch")
def classification(v):
    z=np.tile(v,(3,1))
    l=np.isin(v[:3],list(edge.FOREST)).sum()>=2
    r=np.isin(v[6:],list(edge.FOREST)).sum()>=2
    out={}
    for name,opening in (("all_open",edge.OPEN),("natural_open",edge.NAT_OPEN)):
        q=edge.classify(z,opening)
        q.update(both_forested=float(l and r),center_tree_majority=float(np.isin(v[3:6],list(edge.FOREST)).sum()>=2),
                 center_built_majority=float((v[3:6]==50).sum()>=2))
        out[name]=q
    return out

def profile(v,classes):
    w=np.isin(v,list(classes))
    return {str(x):float(w[np.abs(np.array(edge.CROSS))==x].mean()) for x in OFFSETS}

def get_transects(s):
    lon,lat=s["centers"][0]
    f=Transformer.from_crs(4326,f"+proj=aeqd +lat_0={lat} +lon_0={lon} +datum=WGS84 +units=m +no_defs",always_xy=True)
    inv=Transformer.from_crs(f.target_crs,4326,always_xy=True)
    x,y=f.transform(*s["centers"][2]);d=math.hypot(x,y)
    if abs(d-500.)>1e-5:raise ValueError("Original control distance changed")
    ux,uy=x/d,y/d
    for off,pt in zip((0,-500,500),s["centers"]):
        q=f.transform(*pt)
        if math.hypot(q[0]-ux*off,q[1]-uy*off)>1e-5:raise ValueError("Original control axis changed")
    return [inv.transform(ux*(off+b),uy*(off+b)) for off in (0,-500,500) for b in edge.CROSS]

def values(r,k,d):
    return r["profile"][k][d]
def diff(groups,fn):
    a,b=(groups[c] for c in CATS);means=[statistics.mean(fn(r) for r in rr) for rr in (a,b)]
    h,G=base.block_ci([(1,a,fn),(-1,b,fn)])
    m=means[0]-means[1]
    return {"means":means,"difference":m,"interval95_spatial_approx":[m-h,m+h],"joint_blocks":G}

def assess(rows,previous):
    groups={c:[r for r in rows if r["status_class"]==c] for c in CATS}
    if [len(groups[c]) for c in CATS]!=[403,435]:raise ValueError("Original complete support changed")
    curves={}
    for k in GROUPS:
        curves[k]={}
        for d in OFFSETS:
            curves[k][str(d)]={name:diff(groups,lambda r:values(r,k,str(d))[i]) for i,name in enumerate(("rail","control","excess"))}
    for d in OFFSETS:
        for cat in range(2):
            for role in ("rail","control"):
                check(sum(curves[str(k)][str(d)][role]["means"][cat] for k in cover.CLASS),1.)
    def center(r):return (values(r,"50","0")[2]+2*values(r,"50","10")[2])/3
    def outer(r):return (values(r,"50","100")[2]+values(r,"50","150")[2])/2
    def atten(r):return center(r)-outer(r)
    center0=diff(groups,center);outer0=diff(groups,outer);delta=diff(groups,atten)
    old=previous["primary"]["contrasts"]["excess"]
    for a,b in zip(center0["means"],old["means"]):check(a,b)
    check(center0["difference"],old["difference"])
    for a,b in zip(center0["interval95_spatial_approx"],old["interval95_spatial_approx"]):check(a,b)
    by={c:collections.defaultdict(list) for c in CATS}
    for c,rr in groups.items():
        for r in rr:by[c][tuple(r["block1000"])].append(r)
    a,b=(by[c] for c in CATS);keys=sorted(set(a)&set(b))
    w=np.array([min(len(a[k]),len(b[k])) for k in keys],float)
    if len(keys)!=66 or int(w.sum())!=228:raise ValueError("Original shared block support changed")
    rng=np.random.default_rng(20261201);ix=rng.integers(0,len(keys),size=(1999,len(keys)))
    shared={}
    for k,fn in (("center",center),("outer",outer),("attenuation",atten)):
        z=np.array([statistics.mean(map(fn,a[j]))-statistics.mean(map(fn,b[j])) for j in keys])
        m=float(w@z/w.sum());sim=(w[ix]*z[ix]).sum(axis=1)/w[ix].sum(axis=1)
        shared[k]={"difference":m,"interval95_block_bootstrap":[float(x) for x in np.quantile(sim,[.025,.975])]}
    check(shared["center"]["difference"],previous["shared_block"]["contrasts"]["built_center"]["excess"]["difference"])
    return {"curves":curves,"primary":{"center":center0,"outer":outer0,"attenuation":delta},
            "shared_block":{"blocks":66,"overlap_draw_equivalents":228,"results":shared}}

def main():
    p=argparse.ArgumentParser()
    for k in ("rail-dir","census","status","sample","background","out"):p.add_argument("--"+k,type=Path,required=True)
    args=p.parse_args();s=bio.sites(args);old=bio.read_bg(args.background);orig=audit.load(args.sample)
    lookup={(r["status_class"],r["draw"]):r for r in old["rows"] if r.get("controls") is not None}
    tiles=cover.Tiles();rows=[]
    try:
        with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR",GDAL_HTTP_TIMEOUT="45",GDAL_HTTP_MAX_RETRY="1",CPL_VSIL_CURL_ALLOWED_EXTENSIONS=".tif"):
            for i,r in enumerate(s.values()):
                v=edge.read_classes(tiles,get_transects(r))
                q=lookup[r["status_class"],r["draw"]]
                for a,b in zip(v,[q["measurement"],*q["controls"]]):check(classification(a),b)
                out={"status_class":r["status_class"],"draw":r["draw"],"block1000":r["block"],"profile":{}}
                for k,classes in GROUPS.items():
                    a,b,c=[profile(x,classes) for x in v]
                    out["profile"][k]={d:[a[d],(b[d]+c[d])/2,a[d]-(b[d]+c[d])/2] for d in a}
                rows.append(out)
                if (i+1)%64==0:print(json.dumps({"replayed_complete_transects":i+1}),flush=True)
    finally:tiles.close()
    receipt={**orig["tile_receipts"],**old["tile_receipts"]}
    for k,v in tiles.receipts.items():
        if k not in receipt:raise ValueError("Unexpected new tile")
        for attr in ("bytes","etag","last_modified"):
            if v[attr]!=receipt[k][attr]:raise ValueError("Original tile receipt mismatch")
    result=assess(rows,old)
    z={"version":"global-railkm-distance-profile-v1","source_sample_sha256":audit.SHA,"source_background_sha256":bio.BG_SHA,
       "all_original_classifiers_replayed":True,"n_rows":len(rows),"tiles_replayed":len(tiles.receipts),**result,
       "limits":["Same original 838 draws, no new sites or offsets; diagnostic not independent validation",
                 "Offsets from sampled tangent, not measured nearest-track distance or railway width",
                 "WorldCover 2021 vs 2026 map; built class not direct disturbance measurement; control may include roads",
                 "No direct species use, causal attribution, recovery or operation history"]}
    args.out.parent.mkdir(parents=True,exist_ok=True);args.out.write_text(json.dumps(z,allow_nan=False))
    print(json.dumps({k:v for k,v in z.items() if k!="curves"},allow_nan=False),flush=True)
    print(json.dumps({"selected_profiles":{k:z["curves"][k] for k in ("50","10","shrub_grass_bare")}},allow_nan=False),flush=True)
if __name__=="__main__":main()
