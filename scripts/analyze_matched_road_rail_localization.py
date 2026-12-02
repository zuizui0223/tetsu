#!/usr/bin/env python3
"""Exact pixel replay of matched rail and road central-to-outer localization."""
import argparse,collections,hashlib,json,math,zipfile
from pathlib import Path
import numpy as np
import rasterio
import analyze_matched_road_rail_edge as matched
import analyze_single_rail_forest_edge as single
import analyze_paired_rail_forest_edge as edge
import analyze_world_railstatus_local_worldcover as cover
import audit_world_railstatus_local_pair_support as geom
SHA="2d7d4521ef23d065d3fe076f152e121547b3e2b0ae8c361fd07a16e7e91c0bb7"
SIDES=("active","inactive","road")
CONTRASTS=(("active","road"),("active","inactive"),("inactive","road"))
OFFSETS=(0,10,50,100,150)
B=3999
def check(a,b):
    if isinstance(a,dict):
        if set(a)!=set(b):raise ValueError("Replay dictionary changed")
        for k in a:check(a[k],b[k])
    elif isinstance(a,(list,tuple)):
        if len(a)!=len(b):raise ValueError("Replay list changed")
        for x,y in zip(a,b):check(x,y)
    elif isinstance(a,(int,float)) and not isinstance(a,bool):
        if not math.isclose(a,b,rel_tol=1e-10,abs_tol=1e-8):raise ValueError(f"Replay numeric mismatch {a} {b}")
    elif a!=b:raise ValueError("Replay metadata mismatch")
def load(p):
    if hashlib.sha256(p.read_bytes()).hexdigest()!=SHA:raise ValueError("Matched ZIP digest mismatch")
    with zipfile.ZipFile(p) as z:
        n=[x for x in z.namelist() if x.rsplit("/",1)[-1]=="matched_road_rail_edge.json"]
        if len(n)!=1:raise ValueError("Wrong archive member")
        v=json.loads(z.read(n[0]))
    if v["version"]!="matched-road-rail-edge-v1" or v["complete_triples"]!=60 or v["complete_blocks"]!=28 or not v["prior_replayed"]:raise ValueError("Original triple frame mismatch")
    check(matched.effects(v["rows"]),v["effects"])
    return v
def pixel_read(tiles,coords,old):
    v=edge.read_classes(tiles,coords*3)
    if not np.array_equal(v[0],v[1]) or not np.array_equal(v[1],v[2]):raise ValueError("Duplicate pixel mismatch")
    l=np.isin(v[0,:3],list(edge.FOREST)).sum()>=2;r=np.isin(v[0,6:],list(edge.FOREST)).sum()>=2
    q={}
    for d,opening in (("all_open",edge.OPEN),("natural_open",edge.NAT_OPEN)):
        q[d]=edge.classify(v,opening);q[d]["both_forested"]=float(l and r)
    check(q,old)
    return v[0].tolist()
def summarize(rows,previous):
    groups=collections.defaultdict(list)
    for r in rows:groups[tuple(r["block1000"])].append(r)
    blocks=sorted(groups)
    if len(rows)!=60 or len(blocks)!=28:raise ValueError("Frozen support mismatch")
    rng=np.random.default_rng(20261202);ii=rng.integers(0,len(blocks),(B,len(blocks)))
    def value(r,s,endpoint):
        v=np.array(r["classes"][s])==50
        if endpoint=="central":return float(v[3:6].mean())
        if endpoint=="outer":return float(v[[0,1,7,8]].mean())
        if endpoint=="localization":return float(v[3:6].mean()-v[[0,1,7,8]].mean())
        return float(v[np.abs(np.array(edge.CROSS))==int(endpoint)].mean())
    result={}
    for endpoint in ("central","outer","localization",*map(str,OFFSETS)):
        a={s:np.array([np.mean([value(r,s,endpoint) for r in groups[k]]) for k in blocks]) for s in SIDES}
        def est(v,family=False):
            sim=v[ii].mean(1)
            q={"estimate":float(v.mean()),"interval95_block_bootstrap":np.quantile(sim,[.025,.975]).tolist()}
            if family:q["interval_family95_bonferroni"]=np.quantile(sim,[.0125,.9875]).tolist()
            return q
        z={s:est(v) for s,v in a.items()}
        z.update({s+"_minus_"+t:est(a[s]-a[t],endpoint=="localization" and s=="active") for s,t in CONTRASTS})
        result[endpoint]=z
    for s in SIDES:
        check(result["central"][s]["estimate"],previous["effects"]["all_open_built_center"][s]["estimate"])
    for s,t in CONTRASTS:
        k=s+"_minus_"+t;check(result["central"][k]["estimate"],previous["effects"]["all_open_built_center"][k]["estimate"])
        check(result["localization"][k]["estimate"],result["central"][k]["estimate"]-result["outer"][k]["estimate"])
    return result
def main():
    p=argparse.ArgumentParser()
    for k in ("rail-dir","census","status","single","matched","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();old=matched.load_old(a.single);previous=load(a.matched)
    status=json.loads(a.status.read_text())
    if status["source_Overture_release"]!=geom.SOURCE_RELEASE:raise ValueError("Wrong rail source")
    paths=geom.validate_files(a.rail_dir,json.loads(a.census.read_text()))
    pairs,rails,qa=cover.frozen_points(paths,status)
    check(qa,previous["geometry_replay"])
    lookup={r["draw"]:r for r in old["rows"]};want={r["draw"]:r for r in previous["rows"]}
    if len(pairs)!=126 or {p["draw"] for p in pairs}!=set(lookup):raise ValueError("Original pair frame changed")
    roads,census,source_sha=matched.extract(pairs)
    check(census,previous["source_counts"]);check(source_sha,previous["source_inventory_sha256"])
    choices=[];counts=collections.Counter()
    for p in pairs:
        q,reason=matched.choose(p,roads[p["draw"]],rails[p["draw"]]);counts[reason]+=1
        if q is not None and all("rail" in lookup[p["draw"]][s] for s in SIDES[:2]):choices.append((p,q))
    check(dict(counts),previous["geometry_counts"])
    if len(choices)!=previous["geometry_pairs"] or {p["draw"] for p,q in choices}!=set(want):raise ValueError("Original complete triple geometry changed")
    print(json.dumps({"replayed_geometry_pairs":len(choices),"source_inventory_sha256":source_sha}),flush=True)
    tiles=cover.Tiles();rows=[]
    try:
        with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR",GDAL_HTTP_TIMEOUT="45",GDAL_HTTP_MAX_RETRY="1",CPL_VSIL_CURL_ALLOWED_EXTENSIONS=".tif"):
            for p,q in choices:
                r=want[p["draw"]]
                check(r["block1000"],[k//10 for k in p["block100"]])
                for k in ("road_class","distance_to_active","distance_to_inactive"):check(q[k],r[k])
                v={}
                for s,cat in (("active",geom.ACTIVE),("inactive",geom.INACTIVE)):
                    pos,reason=single.layout(p[s],cat,rails[p["draw"]])
                    if reason!="complete" or "rail" not in pos:raise ValueError("Original rail tangent changed")
                    check(r[s]["rail"],lookup[p["draw"]][s]["rail"])
                    v[s]=pixel_read(tiles,pos["rail"],r[s]["rail"])
                v["road"]=pixel_read(tiles,q["coords"],r["road"])
                rows.append({"draw":p["draw"],"block1000":r["block1000"],"road_class":r["road_class"],"classes":v})
    finally:tiles.close()
    old_tiles={**old["tile_receipts"],**previous["tile_receipts"]}
    for k,v in tiles.receipts.items():
        if k not in old_tiles:raise ValueError("Unexpected tile")
        for attr in ("bytes","etag","last_modified"):check(v[attr],old_tiles[k][attr])
    result=summarize(rows,previous)
    out={"version":"matched-road-rail-localization-v1","matched_zip_sha256":SHA,"single_zip_sha256":matched.OLD_SHA,
         "original_geometry_and_classifiers_replayed":True,"n":len(rows),"blocks":28,"tiles_replayed":len(tiles.receipts),
         "results":result,"rows":rows,"limits":["Same conditional 60 matched triples, not independent sample",
         "Outer points not screened for other infrastructure; road classes not traffic/width matched",
         "Nominal perpendicular offsets, not actual effect width; 2021 cover vs 2026 map",
         "No equivalence, causality, actual operation, recovery or biological response inference"]}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,allow_nan=False))
    print(json.dumps({k:v for k,v in out.items() if k!="rows"},allow_nan=False),flush=True)
if __name__=="__main__":main()
