#!/usr/bin/env python3
"""New, map-only three-label common-geography probability sample. No imagery/biology."""
import argparse,collections,hashlib,json,math,random
from pathlib import Path
from pyproj import Geod,Transformer
from build_global_Overture_physical_connector_components_v361 import validate_files
from sample_entire_global_GERS_railkm_WGS84_v368b import stream_source_rails,seg_m,true_WGS84_geodesic_at
from aggregate_world_rail_by_status_railstatus import category,flags_of
import analyze_global_unconditional_railkm_habitat as base
import analyze_global_railkm_local_background as bg
import audit_world_railstatus_local_pair_support as geo

GROUPS=("active_candidate","disused","abandoned")
BLOCK=1000000;MIN_KM=10;MAX_BLOCKS=48;DRAWS=8
MIN_BLOCKS=20;MIN_EQUIV=100
SEED="tetsu-three-map-label-overlap-new-probability-20261201-v1"
G=Geod(ellps="WGS84")
EQ=Transformer.from_crs(4326,6933,always_xy=True)
SOURCE_N=2054855
EXPECTED={"active_normal":(1536226,2237043.481335965),"inactive_normal":(369897,487283.45299231214)}
def rng(*v):return random.Random(hashlib.sha256(repr((SEED,*v)).encode()).hexdigest())
def whole_label(r):
    c=category(r);f=flags_of(r)
    if c not in base.CATS:return None,"not_conventional_active_inactive"
    if f&base.BAD:return None,"any_nonsurface_flag"
    if c=="active_normal":return "active_candidate","eligible"
    a=f&{"is_disused","is_abandoned"}
    if len(a)!=1:return None,"mixed_or_missing_inactive_flags"
    flag=next(iter(a))
    whole=any(isinstance(z,dict) and flag in (z.get("values") or ()) and
        (z.get("between") is None or list(z["between"])==[0,1]) for z in (r.get("rail_flags") or ()))
    if not whole:return None,"not_whole_segment_flag"
    return flag.removeprefix("is_"),"eligible"
def block(x,y):
    u,v=EQ.transform(x,y)
    if not math.isfinite(u) or not math.isfinite(v):return None
    return math.floor(u/BLOCK),math.floor(v/BLOCK)
def eligible(r,g):
    k,why=whole_label(r)
    if k is None:return None,None,why
    a,b,c,d=g.bounds
    if max(abs(b),abs(d))>75 or c-a>180 or a<=-180 or c>=180:return None,None,"geographic_limit"
    x,y=block(a,b),block(c,d)
    if x is None or x!=y:return None,None,"cross_block_or_invalid"
    return k,x,"eligible"
def scan(paths):
    n=0;counts=collections.Counter();length=collections.Counter();by=collections.defaultdict(collections.Counter)
    excluded=collections.Counter();eligible_counts=collections.Counter()
    for r in stream_source_rails(paths):
        n+=1;c=category(r)
        if c not in base.CATS:continue
        g,L=seg_m(r,G);counts[c]+=1;length[c]+=L
        k,b,why=eligible(r,g)
        if k is None:excluded[c+"|"+why]+=L;continue
        by[b][k]+=L;eligible_counts[k]+=1
    if n!=SOURCE_N or any(counts[c]!=v[0] or abs(length[c]/1000-v[1])>.00005 for c,v in EXPECTED.items()):raise ValueError("original global status totals failed replay")
    if abs(sum(length.values())-sum(excluded.values())-sum(sum(v.values()) for v in by.values()))>.1:raise ValueError("population length accounting")
    return by,{"all_world_rows":n,"original_counts":dict(counts),"original_km":{k:v/1000 for k,v in length.items()},
               "eligible_segments_by_label":dict(eligible_counts),"eligible_km_by_label":{k:sum(v[k] for v in by.values())/1000 for k in GROUPS},
               "excluded_km_by_original_group_and_reason":{k:v/1000 for k,v in sorted(excluded.items())}}
def select_blocks(by):
    available=sorted(b for b,v in by.items() if all(v[k]>=MIN_KM*1000 for k in GROUPS))
    chosen=sorted(rng("blocks").sample(available,min(MAX_BLOCKS,len(available))))
    return available,chosen
def sample(paths,by,chosen):
    targets={};acc=collections.Counter();cur=collections.Counter();draws=[]
    for i,b in enumerate(chosen):
        for j,k in enumerate(GROUPS):
            z=(b,k);r=rng("draw",b,k)
            targets[z]=sorted((r.random()*by[b][k],(i*len(GROUPS)+j)*DRAWS+m) for m in range(DRAWS))
    n=0
    for r in stream_source_rails(paths):
        n+=1;c=category(r)
        if c not in base.CATS:continue
        g,L=seg_m(r,G);k,b,_=eligible(r,g);z=(b,k)
        if z not in targets:continue
        lo=acc[z];hi=lo+L
        while cur[z]<DRAWS and targets[z][cur[z]][0]<hi:
            t,i=targets[z][cur[z]]
            if L<=0 or t<lo:raise ValueError("draw cumulative length mismatch")
            xy=true_WGS84_geodesic_at(g,(t-lo)/L,G)
            if block(*xy)!=b:raise ValueError("draw outside frozen block")
            coords,why=base.coordinates(g,xy)
            draws.append({"draw":i,"label":k,"block1000":list(b),"lon":xy[0],"lat":xy[1],
                          "eligible_surface":True,"coords":coords,"geometry_status":why})
            cur[z]+=1
        acc[z]=hi
    if n!=SOURCE_N or any(cur[z]!=DRAWS or abs(acc[z]-by[z[0]][z[1]])>.05 for z in targets):raise ValueError("incomplete probability draw replay")
    if len(draws)!=len(chosen)*len(GROUPS)*DRAWS or len({r["draw"] for r in draws})!=len(draws):raise ValueError("draw count")
    return sorted(draws,key=lambda r:r["draw"])
def digest(obj):return hashlib.sha256(json.dumps(obj,sort_keys=True,ensure_ascii=False,separators=(",",":"),allow_nan=False).encode()).hexdigest()
def support(rows):
    by=collections.defaultdict(collections.Counter);bycat=collections.defaultdict(collections.Counter)
    for r in rows:
        k=r["label"];why=r["control_status"]
        bycat[k][why]+=1
        if why=="complete_geometry":by[tuple(r["block1000"])][k]+=1
    shared=sorted(b for b,v in by.items() if all(v[k] for k in GROUPS))
    equiv=sum(min(by[b][k] for k in GROUPS) for b in shared)
    return {"by_label_status":{k:dict(bycat[k]) for k in GROUPS},
            "three_label_shared_blocks":len(shared),"three_label_overlap_draw_equivalents":equiv,
            "shared_blocks_complete_draws_by_label":{k:sum(by[b][k] for b in shared) for k in GROUPS},
            "pairwise_diagnostic":{a+"_minus_"+b:{"common_blocks":sum(v[a]>0 and v[b]>0 for v in by.values()),
                "overlap_draw_equivalents":sum(min(v[a],v[b]) for v in by.values())} for a,b in (("active_candidate","disused"),("disused","abandoned"),("active_candidate","abandoned"))},
            "status":"passes_geometry_only" if len(shared)>=MIN_BLOCKS and equiv>=MIN_EQUIV else "insufficient_geometry"}
def control_geometry(paths,draws):
    eligible_rows=[r for r in draws if r["coords"] is not None]
    local,qa=geo.local_geometry(paths,eligible_rows)
    rows=[]
    for r in draws:
        item={k:r[k] for k in ("draw","label","block1000","geometry_status")}
        if r["coords"] is None:why="no_tangent_or_geographic_support"
        elif r["draw"] not in local:why="no_local_window"
        else:
            controls,why=bg.controls(r,local[r["draw"]])
            if (controls is not None)!=(why=="complete_geometry"):raise ValueError("inconsistent control geometry gate")
        item["control_status"]=why;rows.append(item)
    return rows,qa
def selftest():
    r={"subtype":"rail","class":"standard_gauge","rail_flags":[]}
    assert whole_label(r)[0]=="active_candidate"
    r["rail_flags"]=[{"values":["is_disused"],"between":[0,1]}];assert whole_label(r)[0]=="disused"
    r["rail_flags"]=[{"values":["is_disused"],"between":[.1,1]}];assert whole_label(r)[0] is None
    r["rail_flags"]=[{"values":["is_abandoned","is_disused"]}];assert whole_label(r)[0] is None
    by={(i,0):collections.Counter({k:10000 for k in GROUPS}) for i in range(55)}
    a,b=select_blocks(by);assert len(a)==55 and len(b)==48 and b==select_blocks(by)[1]
    rows=[{"label":k,"block1000":[i,0],"control_status":"complete_geometry"} for i in range(20) for k in GROUPS for j in range(5)]
    assert support(rows)["status"]=="passes_geometry_only"
    assert support(rows[:-1])["status"]=="insufficient_geometry"
def main():
    p=argparse.ArgumentParser()
    for k in ("rail-dir","census","out"):p.add_argument("--"+k,type=Path)
    p.add_argument("--self-test",action="store_true");a=p.parse_args();selftest()
    if a.self_test:return
    paths=validate_files(a.rail_dir,json.loads(a.census.read_text()))
    by,qa=scan(paths);available,chosen=select_blocks(by)
    out={"version":"global-three-label-overlap-new-geometry-v1","population":qa,"eligible_blocks":len(available),
         "selected_blocks":len(chosen),"chosen_block_frame_sha256":digest(chosen),"selected_block_count_by_design":len(chosen),
         "seed":SEED,"block_width_m":BLOCK,"minimum_label_km_per_block":MIN_KM,"draws_per_label_per_block":DRAWS,
         "limits":["New probability draws from same map; whole pure segment and within-block restriction changes target.",
                   "Uniform block sampling then within-label mapped length draws with replacement; no new land-cover or biological outcomes.",
                   "Complete geometry does not prove true physical state or actual non-operation; 500m offsets only rail-screened.",
                   "No raw point coordinates exported; no temporal, causal or worldwide all-corridor recovery inference."]}
    print(json.dumps({k:v for k,v in out.items() if k!="limits"},allow_nan=False),flush=True)
    if len(chosen)<MIN_BLOCKS or len(chosen)*DRAWS<MIN_EQUIV:out["status"]="insufficient map-frame ceiling"
    else:
        draws=sample(paths,by,chosen)
        out["draw_cohort_sha256"]=digest(draws)
        out["draws"]=len(draws)
        rows,lqa=control_geometry(paths,draws)
        out.update(local_geometry_qa=lqa,geometry_rows=rows,geometry_cohort_sha256=digest(rows),support=support(rows))
        out["status"]=out["support"]["status"]
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,allow_nan=False,indent=2));print(json.dumps({k:v for k,v in out.items() if k!="geometry_rows"},allow_nan=False),flush=True)
if __name__=="__main__":main()
