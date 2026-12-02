#!/usr/bin/env python3
"""Outcome-blind legal-date / plant-observation upper-bound preflight.
Pinned geometry helpers; no species names, dates of individual observations or coordinates exported.
Legal completion dates are not last-train dates. A passing upper bound is NOT adequate biological support.
"""
import argparse, collections, json, math, time, urllib.parse, urllib.request
from pathlib import Path
import audit_stb_dated_rail_cohort as s
import analyze_stb_glcfcs30d as old
from build_global_Overture_physical_connector_components_v361 import validate_files
from shapely.strtree import STRtree
from pyproj import Geod

YEARS=set(range(2020,2024))
MIN_DOCKETS=25
MIN_BLOCKS=8
MIN_OBS=20
GEOD=Geod(ellps="WGS84")

def phase(y):
    if y not in YEARS: raise ValueError("calendar out of range")
    return [(f"{y-2}-01-01",f"{y-1}-12-31"),(f"{y+1}-01-01",f"{y+2}-12-31")]

def source():
    raw={}; receipts={}
    for kind,(name,n) in s.LAYERS.items():
        raw[kind],receipts[kind]=s.fetch_layer(name,n)
        if receipts[kind]["receipt"]["sha256"]!=old.EXPECTED[kind]:
            raise ValueError("STB source digest changed: "+kind)
    events,qa=s.group_events(raw)
    if qa.get("abandoned_complete_docket")!=423 or qa.get("railbanked_complete_docket")!=138:
        raise ValueError("original docket grouping failed replay")
    eligible=[r for r in events if r[2] in YEARS]
    counts={k:{str(y):sum(a==k and b==y for a,_,b,_ in eligible) for y in sorted(YEARS)} for k in old.KINDS}
    return raw,events,eligible,{"receipts":receipts,"original_grouping":dict(qa),"legal_completion_year_counts":counts,
        "candidate_abandoned_total":sum(counts["abandoned"].values()),
        "candidate_railbanked_total":sum(counts["railbanked"].values()),
        "calendar_joint_glc_through_2022_abandoned_upper":counts["abandoned"]["2020"]}

def choose(events,raw,active):
    # Same pinned midpoint, competing geometry, digest and site selection rules; only legal date eligibility changed.
    at=STRtree(active)
    histories=[(key,g) for rr in raw.values() for key,y,g in rr if g is not None]
    ht=STRtree([g for k,g in histories])
    qa=collections.Counter(); chosen=[]; occupied=[]
    for kind,key,y,g in sorted(events,key=lambda r:old.digest(r[0],r[1])):
        screened=[]; good=[]
        for line in (list(g.geoms) if g.geom_type=="MultiLineString" else [g]):
            L=line.length;n=max(1,math.ceil(L/1000))
            for i in range(n):
                p=line.interpolate((i+.5)*L/n)
                if len(at.query(p,predicate="dwithin",distance=500)):continue
                good.append((p,L/n))
        if sum(w for p,w in good)<5000:
            qa[kind+"_competing_rail_or_length_excluded"]+=1;continue
        for p,w in good:
            if any(histories[int(i)][0]!=key for i in ht.query(p,predicate="dwithin",distance=500)):continue
            screened.append((p,w))
        km=sum(w for p,w in screened)/1000
        if km<5:qa[kind+"_cross_docket_geometry_excluded"]+=1;continue
        pp=[];b=None
        for p,w in sorted(screened,key=lambda v:old.digest(key,round(v[0].x,3),round(v[0].y,3))):
            k=old.block(p)
            if b is not None and k!=b:continue
            if any(p.distance(q)<1000 for q in occupied):continue
            b=k;pp.append(p);occupied.append(p)
            if len(pp)==3:break
        if pp:chosen.append({"kind":kind,"year":y,"km":km,"block":b,"points":pp})
        else:qa[kind+"_separation_excluded"]+=1
    return chosen,dict(qa)

def bbox(lon,lat,radius):
    # Intentionally generous enclosing square (plus margin), not exact eligibility.
    rr=radius*1.2+30
    pts=[GEOD.fwd(lon,lat,a,rr)[:2] for a in range(0,360,5)]
    return {"swlng":min(x for x,y in pts),"nelng":max(x for x,y in pts),
            "swlat":min(y for x,y in pts),"nelat":max(y for x,y in pts)}

def count(lon,lat,radius,dates):
    q={"taxon_id":47126,"quality_grade":"research","geo":"true","d1":dates[0],"d2":dates[1],
       "per_page":1,**bbox(lon,lat,radius)}
    url="https://api.inaturalist.org/v1/observations?"+urllib.parse.urlencode(q)
    time.sleep(1.1)
    try:
        req=urllib.request.Request(url,headers={"User-Agent":"tetsu-academic-observation-support-audit/1.0"})
        with urllib.request.urlopen(req,timeout=30) as response:
            body=json.loads(response.read(3_000_000))
        n=body.get("total_results")
        if not isinstance(n,int) or isinstance(n,bool) or n<0:raise ValueError("invalid total_results")
        return n
    except Exception:
        # Do not export potentially location-containing exception text; failures are unknown.
        return None

def site_state(ns):
    if any(x is not None and x<MIN_OBS for x in ns):return "fails_raw_count_upper"
    if any(x is None for x in ns):return "unknown_source"
    return "passes_raw_count_upper_only"

def audit_counts(chosen):
    by=collections.defaultdict(collections.Counter); possible=collections.defaultdict(list)
    for r in chosen:
        states=[]
        for p in r["points"]:
            lon,lat=old.INV.transform(p.x,p.y)
            # Outer rectangle includes both near and background: upper bound for background, not a count of background.
            ns=[count(lon,lat,120,d) for d in phase(r["year"])]
            if site_state(ns)!="fails_raw_count_upper":
                ns += [count(lon,lat,480,d) for d in phase(r["year"])]
            state=site_state(ns);states.append(state);by[r["kind"]]["sites_"+state]+=1
        # At least one site passing is a generous docket-level ceiling; no site is selected for effect estimation.
        if "passes_raw_count_upper_only" in states:status="passes_raw_count_upper_only"
        elif "unknown_source" in states:status="unknown_source"
        else:status="fails_raw_count_upper"
        by[r["kind"]]["dockets_"+status]+=1
        if status!="fails_raw_count_upper":possible[r["kind"]].append(r)
    return {"counts":{k:dict(by[k]) for k in old.KINDS},
            "possible_including_unknown":old.support([r for k in old.KINDS for r in possible[k]])}

def write(path,out):
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(out,indent=2,allow_nan=False))
    print(json.dumps(out,allow_nan=False),flush=True)

def selftest():
    assert phase(2020)==[("2018-01-01","2019-12-31"),("2021-01-01","2022-12-31")]
    assert phase(2023)[1][1]=="2025-12-31"
    assert site_state([20,21,50,40])=="passes_raw_count_upper_only"
    assert site_state([20,None])=="unknown_source"
    assert site_state([0,None])=="fails_raw_count_upper"
    b=bbox(-90,40,120);assert b["swlng"]<-90<b["nelng"] and b["swlat"]<40<b["nelat"]

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--self-test",action="store_true")
    p.add_argument("--source-only",action="store_true")
    for name in ("rail-dir","census","out"):p.add_argument("--"+name,type=Path)
    a=p.parse_args();selftest()
    if a.self_test:return
    raw,events,eligible,out=source()
    out.update(version="dated-biotic-legal-upper-v1",limits=[
        "Legal completion 2020–23 only; actual last train not verified; later legal completion may follow earlier cessation.",
        "Calendar ceiling is for legal-date candidates, not census of all actual closures.",
        "Approximate STB applicant alignments; future rail map selection; no physical imagery or traits queried.",
        "All research-grade Plantae raw rectangle totals are optimistic ceilings, not wild nonwoody species, precise spatial records, observer counts, season overlap or trait coverage.",
        "No raw records exported; failed API queries unknown, not zero; no ecological effect estimated."
    ])
    if out["candidate_abandoned_total"]<MIN_DOCKETS:
        out["status"]="insufficient legal-date candidates for planned cohort";write(a.out,out);return
    if a.source_only:
        out["status"]="calendar upper bound only";write(a.out,out);return
    paths=validate_files(a.rail_dir,json.loads(a.census.read_text()))
    active,inactive,mapqa=s.current_map(paths)
    prior=s.metric(events,active,inactive)
    for k,n,km in (("abandoned",96,2805.725),("railbanked",50,1661.985)):
        if prior[k]["n_temporal_ge5km"]!=n or prior[k]["screened_km_proxy"]!=km:
            raise ValueError("previous map screen failed replay")
    chosen,qa=choose(eligible,raw,active);sup=old.support(chosen)
    out.update(map_replay=True,map_qa=mapqa,geometry_qa=qa,geometry_support=sup)
    if sup["abandoned"]["n_dockets"]<MIN_DOCKETS or sup["abandoned"]["n_blocks"]<MIN_BLOCKS:
        out["status"]="insufficient geometry support";write(a.out,out);return
    # Run upper-bound queries for abandoned primary only; railbanking remains separate descriptive geometry.
    audit=audit_counts([r for r in chosen if r["kind"]=="abandoned"])
    out["observation_upper"]=audit
    amax=audit["possible_including_unknown"]["abandoned"]
    out["status"]=("insufficient even at optimistic raw-count ceiling" if
        amax["n_dockets"]<MIN_DOCKETS or amax["n_blocks"]<MIN_BLOCKS else
        "upper bound only; strict effort, dates, traits and paired imagery still required")
    write(a.out,out)
if __name__=="__main__":main()
