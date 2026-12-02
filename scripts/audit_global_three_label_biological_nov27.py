#!/usr/bin/env python3
"""Three-label support on distinct November archive. Scan implementation from fdeacb76265f52937db5fde89102e2260ce135b8; only site frame and support aggregation changed."""
import argparse, collections, csv, gzip, hashlib, io, json, math, statistics, time, zipfile
from pathlib import Path
from pyproj import Geod
import analyze_global_unconditional_railkm_habitat as base
import analyze_global_railkm_local_background as bg
import analyze_global_railkm_context_decomposition as prior
import audit_world_railstatus_local_pair_support as geo
import scan_world_railstatus_disturbance_traits as traits
from scan_world_railstatus_verified_plant_size import parse_scaled,add_size
from scan_world_railstatus_observer_split_beta import observer_side
CATS=("active_candidate","disused","abandoned")
GROUPS=("plants","insects")
ROLES=("rail","left","right")
YEAR_SETS={"pooled":("2023","2024","2025"),"early":("2023","2024"),"2025":("2025",)}
AXES={"plants":"height_nonwoody","insects":"edge_affinity"}
MIN_KNOWN={"plants":10,"insects":5}
BG_SHA="be956af3c98be9b527c1af3001fbd17d99896c1595b081ad18c3986f775673e6"
RADIUS=100.
UNC=25.
GEO=Geod(ellps="WGS84")
import analyze_global_three_label_overlap_built_center as stage2
import audit_global_three_label_overlap_sample as geometry
from build_global_Overture_physical_connector_components_v361 import validate_files
import scan_fullworld_2025_iNat_plant_macro_grid_v369 as original_source
import scan_world_railstatus_cross_taxa as original_taxonomy

PIN={"taxa.csv.gz":{"etag":"cb790c5b804ca6f5327f09b0fa705bb7","bytes":40348764,"last_modified":"2026-11-27T23:32:26+00:00","version_id":"null"},
     "observations.csv.gz":{"etag":"402c6f958d082b143c57ded2fdf89fd9-27","bytes":13930099036,"last_modified":"2026-11-27T22:53:40+00:00","version_id":"null"}}
def verify_head(client,key):
    h=client.head_object(Bucket=original_source.S3,Key=key)
    z={"etag":h["ETag"].strip('"'),"bytes":int(h["ContentLength"]),
       "last_modified":h["LastModified"].isoformat(),"version_id":h.get("VersionId")}
    if z!=PIN[key]:raise ValueError("Frozen November source identity changed: "+key)
    return z
def open_november(client,key,etag,expected_bytes):
    z=verify_head(client,key)
    if (etag,expected_bytes)!=(z["etag"],z["bytes"]):raise ValueError("Unexpected source expectation")
    resp=client.get_object(Bucket=original_source.S3,Key=key,IfMatch='"'+etag+'"')
    if (resp["ETag"].strip('"'),int(resp["ContentLength"]),resp.get("VersionId"))!=(etag,expected_bytes,z["version_id"]):
        resp["Body"].close();raise ValueError("Source GET metadata mismatch")
    raw=original_source.HashReader(resp["Body"])
    stream=io.TextIOWrapper(gzip.GzipFile(fileobj=raw),encoding="utf-8",newline="",errors="strict")
    return csv.DictReader(stream,delimiter="\t",quoting=csv.QUOTE_NONE),raw,stream
def install_source(client):
    for key in PIN:verify_head(client,key)
    for mod in (original_source,original_taxonomy,traits):
        for name,key in (("TAXA","taxa.csv.gz"),("OBS","observations.csv.gz")):
            setattr(mod,name+"_ETAG",PIN[key]["etag"])
            setattr(mod,name+"_BYTES",PIN[key]["bytes"])
        mod.open_original_source=open_november
    print(json.dumps({"new_snapshot_frozen":PIN}),flush=True)
def obscured(r,fields):
    for f in ("geoprivacy","taxon_geoprivacy"):
        if f in fields and str(r.get(f) or "").strip().lower() not in ("","open","none","null"):return True
    if "coordinates_obscured" in fields and str(r.get("coordinates_obscured") or "").strip().lower() not in ("","0","f","false","none","null"):return True
    return False

def bin_key(lon,lat):return (math.floor(lon*10),math.floor(lat*10))
def spatial_index(sites):
    index=collections.defaultdict(list)
    for sid,r in sites.items():
        for role,(lon,lat) in zip(ROLES,r["centers"]):
            dy=.002;dx=.002/math.cos(math.radians(abs(lat)+.002))
            if lon-dx<=-180 or lon+dx>=180:raise ValueError("Unexpected dateline site")
            a,b=bin_key(lon-dx,lat-dy);c,d=bin_key(lon+dx,lat+dy)
            for x in range(a,c+1):
                for y in range(b,d+1):index[x,y].append((sid,role,lon,lat))
    return index
def hits(index,lon,lat,u):
    ans=[]
    for sid,role,x,y in index.get(bin_key(lon,lat),()):
        if GEO.inv(lon,lat,x,y)[2]+u<=RADIUS:ans.append((sid,role))
    if len(ans)!=len(set(ans)) or len(ans)!=len({a for a,b in ans}):raise ValueError("Overlapping roles within one draw")
    return ans

def bucket():return [0,set(),set()]
def add(z,t,o):
    z[0]+=1;z[1].add(t);z[2].add(o)
def summarize(z,g,mapping):
    n,s,o=z;known={t for t in s if mapping.get(t,{}).get(AXES[g]) is not None}
    den={t for t in s if g!="plants" or mapping.get(t,{}).get("woody")==0.}
    if not known<=den:raise ValueError("Trait denominator mismatch")
    c=len(known)/len(den) if den else None
    return {"records":n,"species":len(s),"observers":len(o),"trait_denominator":len(den),"known":len(known),"coverage":c,
            "lifeform_known":sum(mapping.get(t,{}).get("woody") is not None for t in s) if g=="plants" else None,
            "pass":len(o)>=3 and len(known)>=MIN_KNOWN[g] and c is not None and c>=.5}
def merge(x):
    out=bucket()
    for n,s,o in x:out[0]+=n;out[1].update(s);out[2].update(o)
    return out

def scan(args,sites):
    ref=json.loads(args.reference.read_text())
    if ref["version"]!="railstatus-disturbance-trait-cells-v1" or not ref["exact_full_and_split_replay"]:raise ValueError("Wrong prior observation reference")
    client=traits.source_client();install_source(client)
    canonical,_,sha=traits.taxonomy(client)
    verify_head(client,"taxa.csv.gz")
    names,allowed,fam,roots=traits.taxonomy_metadata(client,canonical,sha)
    verify_head(client,"taxa.csv.gz")
    if roots!=ref["source"]["target_roots"]:raise ValueError("Target taxonomy drift")
    maps={"plants":traits.load_life(names["plants"],allowed["plants"]),"insects":traits.load_lep(names["insects"],allowed["insects"])}
    scaled,qa_size=parse_scaled(traits.fetch_fig(25600650,45643398,traits.SIZE_SHA))
    qa_size.update(add_size(maps["plants"],scaled,names["plants"],allowed["plants"]))
    pool={}
    for g in GROUPS:
        known=sum(v.get(AXES[g]) is not None for v in maps[g].values())
        if known<100:raise ValueError("Insufficient new-snapshot exact trait support")
        pool[g]={"eligible_taxa":len(allowed[g]),"matched_taxa":len(maps[g]),"known_focal":known,
                 "previous_pool":ref["source"]["pool_counts"][g]}
    print(json.dumps({"new_taxonomy_sha256":sha,"trait_pool":pool}),flush=True)
    del names,scaled
    idx=spatial_index(sites)
    data=collections.defaultdict(bucket);qa=collections.Counter();start=time.monotonic()
    rr,raw,stream=traits.open_original_source(client,"observations.csv.gz",traits.OBS_ETAG,traits.OBS_BYTES)
    fields=set(rr.fieldnames or [])
    if not {"observer_id","latitude","longitude","positional_accuracy","taxon_id","quality_grade","observed_on"}<=fields:raise ValueError("Observation schema drift")
    try:
        for r in rr:
            qa["rows"]+=1
            if qa["rows"]%traits.PROGRESS_EVERY_SOURCE_ROWS==0:print(json.dumps({"scan":dict(qa),"seconds":round(time.monotonic()-start,1)}),flush=True)
            y=r["observed_on"][:4]
            if y not in YEAR_SETS["pooled"] or not r["observed_on"].startswith(y+"-") or r["quality_grade"].strip().lower().replace(" ","_").replace("-","_")!="research":continue
            try:lon,lat=float(r["longitude"]),float(r["latitude"])
            except (ValueError,TypeError):continue
            if not(math.isfinite(lon) and math.isfinite(lat) and -180<=lon<=180 and -90<=lat<=90):continue
            if bin_key(lon,lat) not in idx:continue
            qa["candidate_bin_records"]+=1
            if obscured(r,fields):qa["explicit_obscuration_candidate_bin"]+=1;continue
            try:t=canonical.get(int(r["taxon_id"]))
            except (ValueError,TypeError):qa["unresolved_taxon_candidate_bin"]+=1;continue
            if t is None:qa["unresolved_taxon_candidate_bin"]+=1;continue
            g,t=t
            if g not in GROUPS or t not in allowed[g]:continue
            try:u=float(r["positional_accuracy"])
            except (ValueError,TypeError):qa["target_missing_uncertainty_candidate_bin"]+=1;continue
            if not math.isfinite(u) or not 0<=u<=UNC:
                qa["target_invalid_or_large_uncertainty_candidate_bin"]+=1;continue
            try:o=int(r["observer_id"])
            except (ValueError,TypeError):qa["target_missing_observer_candidate_bin"]+=1;continue
            h=hits(idx,lon,lat,u)
            if not h:continue
            qa[g+"_unique_records"]+=1;qa[g+"_assignments"]+=len(h)
            if len(h)>1:qa[g+"_multiple_draw_records"]+=1
            side=observer_side(o)
            for sid,role in h:add(data[sid,role,g,y,side],t,o)
    finally:stream.close()
    if raw.bytes!=PIN["observations.csv.gz"]["bytes"] or qa["rows"]<288721938:raise ValueError("New observation source incomplete")
    for key in PIN:verify_head(client,key)
    out=[]
    for sid,r in sites.items():
        z={"draw":r["draw"],"status_class":r["status_class"],"block":r["block"],"support":{}}
        for g in GROUPS:
            z["support"][g]={}
            for label,years in YEAR_SETS.items():
                zz={}
                for role in ROLES:
                    full=merge([data.get((sid,role,g,y,i),bucket()) for y in years for i in (0,1)])
                    halves=[merge([data.get((sid,role,g,y,i),bucket()) for y in years]) for i in (0,1)]
                    if halves[0][2]&halves[1][2]:raise ValueError("Observer halves overlap")
                    zz[role]={"full":summarize(full,g,maps[g]),"halves":[summarize(x,g,maps[g]) for x in halves]}
                z["support"][g][label]=zz
        out.append(z)
    return out,dict(qa),{"snapshot_identity":PIN,"obs_sha256":raw.hash.hexdigest(),"taxa_sha256":sha,"height_trait_audit":qa_size,
                         "trait_pool":pool,"explicit_geoprivacy_fields":sorted(fields&{"geoprivacy","coordinates_obscured","taxon_geoprivacy"}),
                         "trait_source_sha256":{"LifeForm":traits.LIFE_SHA,"LepTraits":traits.LEP_SHA,"size_archive":traits.SIZE_SHA}}

def support(rows):
    ans={}
    for g in GROUPS:
        ans[g]={}
        for period in YEAR_SETS:
            by={};block_counts=collections.defaultdict(collections.Counter);half_counts=collections.defaultdict(collections.Counter)
            for c in CATS:
                rr=[r for r in rows if r["status_class"]==c];z=[r["support"][g][period] for r in rr]
                q={}
                for role in ROLES:
                    v=[x[role]["full"] for x in z]
                    q[role]={"nonzero":sum(x["records"]>0 for x in v),"eligible":sum(x["pass"] for x in v),
                      "records_total":sum(x["records"] for x in v),"species_median":statistics.median(x["species"] for x in v),
                      "known_median":statistics.median(x["known"] for x in v),"observers_median":statistics.median(x["observers"] for x in v)}
                ok=[r for r in rr if all(r["support"][g][period][role]["full"]["pass"] for role in ROLES)]
                half=[r for r in rr if all(x["pass"] for role in ROLES for x in r["support"][g][period][role]["halves"])]
                for r in ok:block_counts[tuple(r["block"])][c]+=1
                for r in half:half_counts[tuple(r["block"])][c]+=1
                by[c]={"sites":len(rr),"per_disk":q,"all_three_disks":len(ok),"all_three_disks_blocks":len({tuple(r["block"]) for r in ok}),
                       "all_three_disks_both_halves":len(half),"both_halves_blocks":len({tuple(r["block"]) for r in half})}
            def common(counts):
                kk=[k for k,v in counts.items() if all(v[c]>0 for c in CATS)]
                return {"blocks":len(kk),"overlap_draw_equivalents":sum(min(counts[k][c] for c in CATS) for k in kk)}
            full=common(block_counts);split=common(half_counts)
            gate=all(x["all_three_disks"]>=50 and x["all_three_disks_blocks"]>=20 for x in by.values()) and full["blocks"]>=20 and full["overlap_draw_equivalents"]>=100
            ans[g][period]={"by_status":by,"three_label_common":full,"three_label_observer_split_common":split,"gate":gate}
    return ans

def selftest():
    def disk(ok):return {"full":{"records":1,"species":1,"known":1,"observers":1,"pass":ok},"halves":[{"pass":ok},{"pass":ok}]}
    rr=[{"status_class":c,"block":[i,0],"support":{g:{p:{d:disk(True) for d in ROLES} for p in YEAR_SETS} for g in GROUPS}} for i in range(20) for c in CATS for j in range(5)]
    z=support(rr)
    assert z["plants"]["pooled"]["gate"]
    rr[0]["support"]["plants"]["pooled"]["rail"]["full"]["pass"]=False
    assert not support(rr)["plants"]["pooled"]["gate"]

def main():
    p=argparse.ArgumentParser()
    for k in ("rail-dir","census","geometry","reference","out"):p.add_argument("--"+k,type=Path)
    p.add_argument("--self-test",action="store_true");a=p.parse_args();selftest()
    if a.self_test:return
    previous=stage2.read_zip(a.geometry,stage2.GEOM_SHA,"global_three_label_overlap_geometry.json")
    paths=validate_files(a.rail_dir,json.loads(a.census.read_text()))
    rows,transects=stage2.build_sites(paths,previous)
    # Biological support is conditional on exact original geometry, NOT imagery outcomes.
    sites={r["draw"]:{"draw":r["draw"],"status_class":r["label"],"block":r["block1000"],
                    "centers":[x[4] for x in transects[r["draw"]]]} for r in rows if r["draw"] in transects}
    if collections.Counter(r["status_class"] for r in sites.values())!=dict(zip(CATS,(294,276,338))):raise ValueError("Three-label biological site frame changed")
    print(json.dumps({"new_geometry_replayed":True,"sites":len(sites),"draw_sha":stage2.DRAW_SHA,"geometry_sha":stage2.ROW_SHA}),flush=True)
    rows,qa,receipt=scan(a,sites)
    z={"version":"global-three-label-local-biological-support-nov27-v1","source":receipt,"qa":qa,"summary":support(rows),
       "geometry_sha256":stage2.ROW_SHA,"rows":rows,"limits":["Separate November snapshot; not exact October replay or independent field observations",
                  "Exact geometry-eligible three-label sample; no imagery-outcome selection; 100m disks, reported uncertainty <=25m",
                  "Existing per-disk trait/observer gates, new common three-label >=100 equivalents / >=20 blocks gate; pooled 2023-25 primary support only",
                  "No trait means, biological contrasts, absences or recovery estimated; no raw precise coordinates or identifiers exported"]}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(z,allow_nan=False))
    print(json.dumps({k:v for k,v in z.items() if k!="rows"},allow_nan=False),flush=True)
if __name__=="__main__":main()
