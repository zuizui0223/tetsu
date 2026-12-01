#!/usr/bin/env python3
"""Audit fine-scale biological sampling support without estimating trait effects."""
import argparse, collections, hashlib, json, math, statistics, time, zipfile
from pathlib import Path
from pyproj import Geod
import analyze_global_unconditional_railkm_habitat as base
import analyze_global_railkm_local_background as bg
import analyze_global_railkm_context_decomposition as prior
import audit_world_railstatus_local_pair_support as geo
import scan_world_railstatus_disturbance_traits as traits
from scan_world_railstatus_verified_plant_size import parse_scaled,add_size
from scan_world_railstatus_observer_split_beta import observer_side
CATS=base.CATS
GROUPS=("plants","insects")
ROLES=("rail","left","right")
YEAR_SETS={"pooled":("2023","2024","2025"),"early":("2023","2024"),"2025":("2025",)}
AXES={"plants":"height_nonwoody","insects":"edge_affinity"}
MIN_KNOWN={"plants":10,"insects":5}
BG_SHA="be956af3c98be9b527c1af3001fbd17d99896c1595b081ad18c3986f775673e6"
RADIUS=100.
UNC=25.
GEO=Geod(ellps="WGS84")

def read_bg(p):
    if hashlib.sha256(p.read_bytes()).hexdigest()!=BG_SHA:raise ValueError("Background ZIP SHA mismatch")
    with zipfile.ZipFile(p) as z:
        names=[x for x in z.namelist() if x.rsplit("/",1)[-1]=="global_railkm_local_background.json"]
        if len(names)!=1:raise ValueError("Wrong background ZIP")
        d=json.loads(z.read(names[0]))
    if d["version"]!="global-railkm-local-background-v1" or not d["original_sample_replayed"] or d["source_sample_sha256"]!=prior.SHA:raise ValueError("Wrong background result")
    return d

def sites(args):
    original=prior.load(args.sample);prior.validate(original)
    background=read_bg(args.background)
    status=json.loads(args.status.read_text())
    paths=base.validate_files(args.rail_dir,json.loads(args.census.read_text()))
    lengths,census=base.census(paths,status)
    if census!=original["length_census"]:raise ValueError("Original length census drift")
    rows=base.draw(paths,lengths)
    lookup={(r["status_class"],r["draw"]):r for r in original["rows"]}
    previous={(r["status_class"],r["draw"]):r for r in background["rows"]}
    windows=[];selected=[]
    for r in rows:
        c,i=r["status_class"],r["draw"];q=lookup[c,i]
        for k in ("block1000","point_state","geometry_status","whole_surface"):
            if r[k]!=q[k]:raise ValueError("Original draw changed")
        if q.get("measurement") is None:continue
        if r["coords"] is None or (c,i) not in previous or previous[c,i]["measurement"]!=q["measurement"]:raise ValueError("Original support mismatch")
        r["site_id"]=i+(512 if c==CATS[1] else 0)
        lon,lat=r["coords"][4]
        windows.append({"draw":r["site_id"],"lon":lon,"lat":lat,"eligible_surface":True})
        selected.append(r)
    if len(selected)!=985 or len(previous)!=985:raise ValueError("Original support changed")
    local,qa=geo.local_geometry(paths,windows)
    out={};counts=collections.Counter()
    for r in selected:
        c,i=r["status_class"],r["draw"];q=previous[c,i]
        if r["site_id"] not in local:pos=None;reason="geographic_window_missing"
        else:pos,reason=bg.controls(r,local[r["site_id"]])
        eligible=pos is not None
        if eligible!=(q.get("controls") is not None):raise ValueError("Original control gate changed")
        if not eligible:continue
        out[r["site_id"]]={"status_class":c,"draw":i,"block":tuple(r["block1000"]),
                           "centers":[r["coords"][4],pos[0][4],pos[1][4]]}
        counts[c]+=1
    if counts!=dict(zip(CATS,(403,435))):raise ValueError("Wrong complete site counts")
    print(json.dumps({"geometry_replay":qa,"site_counts":dict(counts)}),flush=True)
    return out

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
    client=traits.source_client();canonical,_,sha=traits.taxonomy(client)
    if sha!=ref["taxa_sha256"]:raise ValueError("Original taxonomy SHA mismatch")
    names,allowed,fam,roots=traits.taxonomy_metadata(client,canonical,sha)
    if roots!=ref["source"]["target_roots"]:raise ValueError("Target taxonomy drift")
    maps={"plants":traits.load_life(names["plants"],allowed["plants"]),"insects":traits.load_lep(names["insects"],allowed["insects"])}
    scaled,qa_size=parse_scaled(traits.fetch_fig(25600650,45643398,traits.SIZE_SHA))
    qa_size.update(add_size(maps["plants"],scaled,names["plants"],allowed["plants"]))
    for g in GROUPS:
        if len(allowed[g])!=ref["source"]["pool_counts"][g]["eligible_taxa"]:raise ValueError("Eligible taxonomy differs")
    if len(maps["insects"])!=ref["source"]["pool_counts"]["insects"]["matched_taxa"] or sum(v.get(AXES["insects"]) is not None for v in maps["insects"].values())!=ref["source"]["pool_counts"]["insects"]["known"][AXES["insects"]]:raise ValueError("Butterfly trait pool drift")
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
    if raw.bytes!=traits.OBS_BYTES or qa["rows"]!=288721938 or raw.hash.hexdigest()!=ref["obs_sha256"]:raise ValueError("Frozen observation source incomplete or different")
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
    return out,dict(qa),{"obs_sha256":raw.hash.hexdigest(),"taxa_sha256":sha,"height_trait_audit":qa_size,
                         "trait_source_sha256":{"LifeForm":traits.LIFE_SHA,"LepTraits":traits.LEP_SHA,"size_archive":traits.SIZE_SHA}}

def support(rows):
    ans={}
    for g in GROUPS:
        ans[g]={}
        for period in YEAR_SETS:
            by={}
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
                by[c]={"sites":len(rr),"per_disk":q,"all_three":len(ok),"all_three_blocks":len({tuple(r["block"]) for r in ok}),
                       "all_three_both_halves":len(half),"both_halves_blocks":len({tuple(r["block"]) for r in half})}
            ans[g][period]={"by_status":by,"gate":all(x["all_three"]>=50 and x["all_three_blocks"]>=20 for x in by.values())}
    return ans

def main():
    p=argparse.ArgumentParser()
    for k in ("rail-dir","census","status","sample","background","reference","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();s=sites(a);rows,qa,receipt=scan(a,s)
    z={"version":"global-railkm-local-biological-support-v1","source":receipt,"qa":qa,"summary":support(rows),"rows":rows,
        "limits":["Support audit only; no trait mean, biological contrast or absences inferred",
                  "Exact original sample and controls; 100m disks, reported accuracy <=25m and full uncertainty inclusion",
                  "Opportunistic observations within disks, not proof of track use; obscuration may remain",
                  "No raw coordinates, taxon, occurrence or observer identifiers exported"]}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(z,allow_nan=False))
    print(json.dumps({k:v for k,v in z.items() if k!="rows"},allow_nan=False),flush=True)
if __name__=="__main__":main()
