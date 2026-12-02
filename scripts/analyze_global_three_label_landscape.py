#!/usr/bin/env python3
"""Landscape association of mapped inactive-rail composition, not local recovery."""
import argparse, collections as C, hashlib, json, math, time
from pathlib import Path
import numpy as np
from scipy.stats import t as student_t
from pyproj import Geod, Transformer
from build_global_Overture_physical_connector_components_v361 import validate_files,SOURCE_RELEASE
from sample_entire_global_GERS_railkm_WGS84_v368b import stream_source_rails,seg_m
from aggregate_world_rail_by_status_railstatus import category,flags_of,rollup
from aggregate_entire_world_GERS_rail_100km_200km_grid_v370 import clip_source_line_to_tiles
from analyze_world_railstatus_disturbance_traits import (
    b,GEO,CORE,CLIMATE,EXTRA,SHARE,TOTAL,linear,extract,climate_extra,attach,
    LIFE_SHA,LEP_SHA,SIZE_SHA,SOURCE_SHA)
from scan_world_railstatus_verified_plant_size import check_old

WIDTHS=(100000,200000)
AXES={"plants":"height_nonwoody","insects":"edge_affinity","birds":"HWI"}
PARTS=("disused","abandoned","inactive_unresolved")
MIX="disused_share_pure_inactive"
UNKNOWN="unresolved_share_inactive"
FIELDS=tuple(k for k in GEO+CORE+CLIMATE+EXTRA+(b.BIO,) if k not in (b.ACTIVE,b.INACTIVE))+(TOTAL,SHARE,UNKNOWN,MIX)
# Primary 100km, land80, coverage50. 200km is scale sensitivity.
MIN_ACTIVE_KM=10.;MIN_PURE_INACTIVE_KM=10.
MIN_CELL=100;MIN_BLOCK=20;MIN_BLOCK_CELLS=4;MIN_SPAN=.25
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def inactive_part(row):
    f=flags_of(row)&{"is_disused","is_abandoned"}
    if len(f)!=1:return PARTS[2]
    flag=next(iter(f))
    # Whole-segment flag only. Partial or mixed flags remain unallocated
    # to either exclusive class; preserve them in original inactive total.
    whole=any(isinstance(z,dict) and flag in (z.get("values") or ()) and
              (z.get("between") is None or list(z["between"])==[0,1])
              for z in (row.get("rail_flags") or ()))
    return flag.removeprefix("is_") if whole else PARTS[2]

def km_lookup(rows):
    return {(r["source_equal_area_grid_ix"],r["source_equal_area_grid_iy"]):r["km"] for r in rows}
def aggregate(paths,old):
    if old["version"]!="railstatus-v1-world-rail-km-by-status-and-class" or old["source_Overture_release"]!=SOURCE_RELEASE:raise ValueError("Wrong original status source")
    fwd=Transformer.from_crs(4326,6933,always_xy=True);inv=Transformer.from_crs(6933,4326,always_xy=True);g=Geod(ellps="WGS84")
    parent=C.defaultdict(float);parts={k:C.defaultdict(float) for k in PARTS}
    n=C.Counter();total=C.Counter();omitted=C.Counter();part_n=C.Counter();part_len=C.Counter();part_omit=C.Counter()
    start=time.monotonic()
    for row in stream_source_rails(paths):
        n["source_rows"]+=1
        k=category(row)
        if k not in ("active_normal","inactive_normal"):continue
        geom,L=seg_m(row,g);n[k]+=1;total[k]+=L
        if k=="inactive_normal":
            q=inactive_part(row);part_n[q]+=1;part_len[q]+=L
            try:assign,miss,_=clip_source_line_to_tiles(geom,L,fwd,inv,g)
            except ValueError:assign,miss={},L
            omitted[k]+=miss;part_omit[q]+=miss
            for xy,m in assign.items():parent[xy]+=m;parts[q][xy]+=m
        if n["source_rows"]%250000==0:print(json.dumps({"geometry_rows":n["source_rows"],"seconds":round(time.monotonic()-start,1)}),flush=True)
    if n["source_rows"]!=2054855:raise ValueError("Incomplete rail scan")
    for k in ("active_normal","inactive_normal"):
        if n[k]!=old["segments"][k] or round(total[k]/1000,3)!=old["total_km"][k]:raise ValueError("Original rail census mismatch "+k)
    if round(omitted["inactive_normal"]/1000,3)!=old["unassigned_km"]["inactive_normal"]:raise ValueError("Original omitted km mismatch")
    if abs(sum(part_len.values())-total["inactive_normal"])>.01:raise ValueError("Partition length mismatch")
    if any(abs(v-sum(z.get(k,0) for z in parts.values()))>.0001 for k,v in parent.items()):raise ValueError("Per-cell length identity failed")
    out={}
    for w in WIDTHS:
        key=str(w);ref=old["grids_km_by_category_and_width"]["inactive_normal"][key]
        if rollup(parent,w)!=ref:raise ValueError("Exact original inactive grid not replayed")
        z={k:km_lookup(rollup(v,w)) for k,v in parts.items()}
        # All active km from authenticated original grid. Whole-status inactive
        # partition does not exclude surface flags at landscape scale.
        out[w]=z
    audit={"n":dict(n),"partition_segments":dict(part_n),"partition_total_km":{k:v/1000 for k,v in part_len.items()},
           "partition_unassigned_km":{k:v/1000 for k,v in part_omit.items()},"exact_inactive_grid_replay":True}
    print(json.dumps({"rail_partition":audit},allow_nan=False),flush=True)
    return out,audit

def enrich_mix(rows,parts):
    out=[]
    for r in rows:
        k=r["key"];a=r["active_normal_km"];i=r["inactive_normal_km"]
        d,ab,u=[parts[c].get(k,0.) for c in PARTS]
        if abs(d+ab+u-i)>.000021:raise ValueError("Rounded cell partition mismatch")
        if a<MIN_ACTIVE_KM or d+ab<MIN_PURE_INACTIVE_KM:continue
        out.append(dict(r,**{MIX:d/(d+ab),UNKNOWN:u/(d+ab+u)}))
    return out

def varying(rows):
    by=C.defaultdict(list)
    for r in rows:by[r["continent"],r["block"]].append(r)
    keep=[v for v in by.values() if len(v)>=MIN_BLOCK_CELLS and max(r[MIX] for r in v)-min(r[MIX] for r in v)>=MIN_SPAN]
    rr=[r for v in keep for r in v]
    return rr,{"n_before_block_gate":len(rows),"n_cells":len(rr),"n_blocks":len(keep),
        "continents":dict(C.Counter(r["continent"] for r in rr)),
        "range_low_high":[min((r[MIX] for r in rr),default=None),max((r[MIX] for r in rr),default=None)]}

def fit(rows):
    rr,qa=varying(rows)
    if qa["n_cells"]<MIN_CELL or qa["n_blocks"]<MIN_BLOCK:return dict(qa,status="insufficient geographic support")
    rr=b.with_epoch(rr,2024)
    if len(set(FIELDS))!=len(FIELDS):raise ValueError("Duplicate model columns")
    # Gate the focal variation after within-block and covariate residualization.
    by=C.defaultdict(list)
    for j,r in enumerate(rr):by[r["continent"],r["block"]].append(j)
    X=np.array([[r[k] for k in FIELDS] for r in rr],float)
    w=np.array(b.block_weights(rr),float)
    if not np.isfinite(X).all() or np.any(w<=0):raise ValueError("Invalid design")
    for ix in by.values():X[ix]-=np.average(X[ix],axis=0,weights=w[ix])
    y=X[:,-1]*np.sqrt(w);Z=X[:,:-1]*np.sqrt(w)[:,None]
    resid=y-Z@np.linalg.lstsq(Z,y,rcond=1e-8)[0]
    sd=float(np.sqrt(np.dot(resid,resid)/sum(w)))
    qa["adjusted_disused_share_sd"]=sd
    if sd<.05:return dict(qa,status="insufficient adjusted composition variation")
    z=linear(rr,FIELDS,"trait_value",MIX)
    if z is None:return dict(qa,status="insufficient rank or residual degrees of freedom")
    beta,scores=z;B=len(scores);se=math.sqrt(B/(B-1)*sum(v*v for v in scores.values()))
    # A 50 percentage-point exchange of pure inactive map label at fixed total,
    # active share and unresolved share, not a time transition or intervention.
    beta*=.5;se*=.5
    q=float(student_t.ppf(.975,B-1));qf=float(student_t.ppf(1-.05/6,B-1))
    return dict(qa,status="estimated",estimate_per_50pp=beta,cluster_se=se,
        interval95=[beta-q*se,beta+q*se],family95_bonferroni=[beta-qf*se,beta+qf*se])

def panel(rows,src,axis,parts):
    base=enrich_mix(rows,parts)
    full=attach(base,src,axis,.5)
    half=[attach(base,src,axis,.5,side=j) for j in (0,1)]
    common=set.intersection(*({r["key"] for r in v} for v in [full,*half]))
    # Independent observer halves share geography, not independent landscapes.
    retest=[fit([r for r in v if r["key"] in common]) for v in [full,*half]]
    return {"n_environment_complete":len(rows),"n_length_eligible":len(base),
        "n_full_trait_eligible":len(full),"n_both_halves_full_common_before_block_gate":len(common),
        "primary":fit(full),"observer_split_common":{"full":retest[0],"half0":retest[1],"half1":retest[2]}}

def selftest():
    r={"rail_flags":[{"values":["is_disused"],"between":[0,1]}]}
    assert inactive_part(r)=="disused"
    assert inactive_part({"rail_flags":[{"values":["is_disused"],"between":[.1,1]}]})==PARTS[2]
    assert inactive_part({"rail_flags":[{"values":["is_abandoned","is_disused"]}]})==PARTS[2]
    assert inactive_part({"rail_flags":[{"values":["is_abandoned"]}]})=="abandoned"
    a=[{"continent":"x","block":i,MIX:j/4} for i in range(20) for j in range(5)]
    assert varying(a)[1]["n_cells"]==100 and varying(a)[1]["n_blocks"]==20
    assert varying(a[:3])[1]["n_cells"]==0

def main():
    p=argparse.ArgumentParser()
    for k in ("rail-dir","census","traits","size","taxa","split","agb","plant","rail","status","built","tree","road","population","ne","climate","out"):p.add_argument("--"+k,type=Path)
    p.add_argument("--self-test",action="store_true");a=p.parse_args();selftest()
    if a.self_test:return
    src,size,prior,split,agb,plant,rail,status,tree,road,pop=map(b.read,(a.traits,a.size,a.taxa,a.split,a.agb,a.plant,a.rail,a.status,a.tree,a.road,a.population))
    checks=b.verify_original_sources(plant,rail);b.verify_replay(prior,plant)
    if src["version"]!="railstatus-disturbance-trait-cells-v1" or not src["exact_full_and_split_replay"] or src["source"]["source_SHA256"]!={"LifeForm":LIFE_SHA,"LepTraits":LEP_SHA,"AVONET":SOURCE_SHA,"size_archive":SIZE_SHA}:raise ValueError("Wrong trait source")
    if size["version"]!="railstatus-verified-scaled-plant-size-cells-v1" or not size["exact_full_split_target_and_life_replay"] or size["prior_cells_sha256"]!=sha(a.traits) or size["source_SHA256"]!={"LifeForm":LIFE_SHA,"size_archive":SIZE_SHA}:raise ValueError("Wrong size source")
    if any(len({q[k] for q in (src,size,split)})!=1 for k in ("obs_sha256","taxa_sha256","split_seed")) or any(prior[k]!=src[k] for k in ("obs_sha256","taxa_sha256")):raise ValueError("Old 2025 source mismatch")
    if agb["version"]!="railstatus-ESA-CCI-v7-10km-woody-agb-2020-2024-v1":raise ValueError("Wrong AGB")
    if tree["source_file_SHA256"]!=b.EXPECTED_SHA or road["source_zip_MD5"]!=b.MD5 or road["source_zip_SHA256"]!="782fe4b609befbb294528d2b7abce212df4d8f883c07775134fe9a6372dae7d9":raise ValueError("Frozen road/tree mismatch")
    if b.sha_file(a.ne)!=b.ORIGINAL_NE_SHA or b.sha_file(a.climate)!=b.WORLDCLIM_SHA or pop["source_archive_SHA256"]!=b.POP_SHA or pop["relative_population_sum_difference"]>.01:raise ValueError("Frozen map/climate/pop mismatch")
    paths=validate_files(a.rail_dir,json.loads(a.census.read_text()))
    parts,rail_audit=aggregate(paths,status)
    built,_=b.read_source_builtup(a.built);land,_=b.source_continents(a.ne);ras,mem,_=b.worldclim_tif(a.climate)
    panels=[]
    try:
        scale,_=b.climate_scale(ras)
        for w in WIDTHS:
            grid=prior["grids"][str(w)];keys={b.key(r) for g in AXES for r in grid[g]}
            clim,_=b.source_climate_lookup(land,ras,scale,keys,w);ext,_=climate_extra(a.climate,ras,clim,w)
            tr=b.make_lookup(tree["source_global_100km_200km_tree_consensus"][str(w)]);rd=b.make_lookup(road["source_global_GRIP4_road_density_by_grid"][str(w)]);pp=b.make_lookup(pop["source_global_GHS_POP2020_by_grid"][str(w)])
            ag20=b.make_lookup(agb["grids"]["2020"][str(w)]);ag24=b.make_lookup(agb["grids"]["2024"][str(w)])
            for g,axis in AXES.items():
                original={tuple(r["key"]):r for r in src["grids"][str(w)][g]}
                tm={tuple(r["key"]):r for r in size["grids"][str(w)][g]} if g=="plants" else original
                expected=extract(split["pairs"][str(w)][g])
                if {k:(tuple(v["full"]),tuple(tuple(x) for x in v["halves"])) for k,v in tm.items()}!=expected:raise ValueError("Original split counts changed")
                if g=="plants":
                    if set(tm)!=set(original):raise ValueError("Size support changed")
                    for k,r in tm.items():
                        for x,y in zip([r["target_full"],*r["target_halves"]],[original[k]["target_full"],*original[k]["target_halves"]]):
                            if x["counts"]!=y["counts"]:raise ValueError("Target counts changed")
                            check_old(x["traits"],y["traits"])
                rows,_,_=b.original_cell_rows([b.convert(v) for v in grid[g]],rail["source_global_gridded_rail_exposure_km_by_cell_width"][str(w)],clim)
                rows,_=b.inject_built(rows,built[str(w)]);rows,_=b.inject_status(rows,status,w)
                rows,_=b.enrich_cells(rows,rd,tr,w,.8);rows,_=b.join_population(rows,pp,rd)
                ready=[]
                for r in rows:
                    k=r["key"]
                    if k not in tm or k not in ext or k not in ag20 or k not in ag24:continue
                    if tuple(tm[k]["full"])!=(r["observations"],r["observers"],r["species"]):raise ValueError("Full census mismatch")
                    av,cv=ag20[k],ag24[k]
                    if min(av["valid_area_m2"],cv["valid_area_m2"])<.9*rd[k]["source_GRIP4_total_land_area_m2"]:continue
                    if any(not math.isfinite(z["agb_Mg_ha"]) or z["agb_Mg_ha"]<0 for z in (av,cv)):raise ValueError("Invalid AGB")
                    ready.append(dict(r,agb2020=av["agb_Mg_ha"],agb2024=cv["agb_Mg_ha"],**ext[k]))
                z={"width":w,"group":g,"trait":axis,**panel(ready,tm,axis,parts[w])}
                panels.append(z);print(json.dumps({"landscape_panel":z},allow_nan=False),flush=True)
    finally:ras.close();mem.close()
    out={"version":"railstatus-three-label-landscape-association-v1","source_replay":checks,"obs_sha256":src["obs_sha256"],"taxa_sha256":src["taxa_sha256"],
         "input_sha256":{"status":sha(a.status),"traits":sha(a.traits),"size":sha(a.size)},"rail_partition":rail_audit,"panels":panels,
         "primary":"100km, land80, trait coverage50, prior environment and flexible effort, local block fixed effects. >=10km active and >=10km pure inactive; >=4 cells and >=.25 pure inactive share span per block, >=100 cells/20 blocks, adjusted share SD>=.05. Three primary trait axes. 200km and matched observer halves sensitivity only.",
         "limits":["Prior frozen 2025 whole-landscape observations, not November local records or independent biological confirmation.",
          "Mapped whole disused vs abandoned flags, residual inactive retained; surface flags not excluded at this landscape scale.",
          "Conditional contrast per 50pp disused share of pure inactive at fixed total mapped normal km, active share and unresolved fraction; not actual operations, structural removal, chronology, ecological recovery or causality.",
          "Author-scaled log plant height, binary butterfly edge affinity and bird HWI among known species; not individual traits or actual track use. No eBird."]}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,allow_nan=False,indent=2))
    print(json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
