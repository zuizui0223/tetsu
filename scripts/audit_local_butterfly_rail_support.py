#!/usr/bin/env python3
"""Outcome-blind local butterfly record support, no trait means or effects."""
import argparse, collections, csv, hashlib, io, json, math, sys, time, urllib.parse, urllib.request, urllib.error
from pathlib import Path
import numpy as np
import sample_butterfly_stratified_habitat as sat

ROOT=47224
YEARS=("2023","2024","2025")
START="2018-01-01"; END="2025-12-31"
RADIUS=1000.; NEAR=100.; FAR=300.; MAX_UNCERT=30.
PAGES=3; PER_PAGE=200; MAX_REQUESTS=216; PAUSE=1.3
CATS=sat.CATS
LEP_SHA="6ec35b8a31e96c971aeaa228a48aae9f107c40c33695f0d470aa4382ca6d635b"
LEP_URL="https://raw.githubusercontent.com/RiesLabGU/LepTraits/f73317d28b38f80923ad8e02cc06d35f5c16ed1f/consensus/consensus.csv"
SEED="tetsu-local-butterfly-support-20261202-v1"
def seed(*x):return hashlib.sha256((SEED+"|"+json.dumps(x,sort_keys=True)).encode()).hexdigest()
def norm(x):return " ".join(x.strip().lower().split())
def trait_source():
    req=urllib.request.Request(LEP_URL,headers={"User-Agent":"tetsu-local-butterfly-support/1.0"})
    with urllib.request.urlopen(req,timeout=45) as r:raw=r.read(8000001)
    if hashlib.sha256(raw).hexdigest()!=LEP_SHA:raise ValueError("LepTraits source identity changed")
    rr=list(csv.DictReader(io.StringIO(raw.decode("utf-8-sig"))))
    if len(rr)!=12448 or not {"Species","EdgeAffinity"}<=set(rr[0]):raise ValueError("trait source schema changed")
    groups=collections.defaultdict(list)
    for r in rr:groups[norm(r["Species"])].append(norm(r["EdgeAffinity"]))
    # Only knownness, no trait direction or response is used by this feasibility audit.
    known={k for k,v in groups.items() if len(v)==1 and v[0] in {
        "edge-associated (strong)","edge-associated (weak)","edge-avoidant (strong)","edge-avoidant (weak)"}}
    return known,{"source_sha256":LEP_SHA,"rows":len(rr),"unique_source_names":sum(len(v)==1 for v in groups.values()),"edge_known_unique_names":len(known),
        "limits":"Exact live species-name match, not frozen taxonomy ID reconciliation; no synonym or genus imputation."}

def select(g,h,b,points):
    if h["geometry_sha256"]!=sat.digest(g["_path"]):raise ValueError("wrong original geometry")
    assert h["version"]=="butterfly-stratified-habitat-v1" and b["version"]=="butterfly-measured-habitat-biological-v1"
    eligible={tuple(r["cell"]):r for r in h["cells"] if all(r["status"][c]["measured_n"]==8 for c in CATS)}
    allowed={tuple(r["cell"]) for r in b["analysis_cells"]}
    assert len(allowed)==192 and allowed<=set(eligible)
    by=collections.defaultdict(list)
    for k in allowed:by[sat.block(eligible[k])].append(k)
    assert len(by)==32
    lookup={(tuple(r["cell"]),r["status"],r["index"]):r for r in points["points"]}
    assert len(lookup)==3192
    # One cell per original block; select one of eight already fixed geometry draws per status.
    # No habitat classes, butterfly counts or trait values enter selection.
    out=[]
    for i,bl in enumerate(sorted(by,key=lambda k:seed("block",k))):
        k=min(by[bl],key=lambda x:seed("cell",x))
        row={"cell":list(k),"continent":eligible[k]["continent"],"block":eligible[k]["block"],"sites":{}}
        for j,c in enumerate(CATS):
            ind=min(range(8),key=lambda x:seed("point",k,c,x))
            coords=lookup[k,c,ind]["coords"]
            row["sites"][c]={"site_id":2*i+j,"draw":ind,"xy":coords[4]}
        out.append(row)
    return out

class Stop(Exception):pass
class API:
    def __init__(self):self.n=0;self.last=0.
    def get(self,params):
        if self.n>=MAX_REQUESTS:raise Stop("fixed request cap")
        time.sleep(max(0.,PAUSE-(time.monotonic()-self.last)));self.last=time.monotonic();self.n+=1
        url="https://api.inaturalist.org/v1/observations?"+urllib.parse.urlencode(params)
        q=urllib.request.Request(url,headers={"User-Agent":"tetsu-local-butterfly-public-feasibility/1.0","Accept":"application/json"})
        try:
            with urllib.request.urlopen(q,timeout=45) as r:data=r.read(16000001)
        except urllib.error.HTTPError as e:
            if e.code in (403,429):raise Stop("HTTP "+str(e.code)+" access/rate-limit stop; no retry") from e
            raise
        if len(data)>16000000:raise ValueError("response cap")
        return json.loads(data)
    def records(self,xy):
        x,y=xy;args={"lat":y,"lng":x,"radius":RADIUS/1000,"taxon_id":ROOT,"quality_grade":"research","d1":START,"d2":END,
                "per_page":PER_PAGE,"order_by":"id","order":"asc"}
        total=None;rows=[];ids=set()
        for p in range(1,PAGES+1):
            z=self.get(dict(args,page=p));n=z.get("total_results");rr=z.get("results")
            if not isinstance(n,int) or n<0 or not isinstance(rr,list) or len(rr)>PER_PAGE:raise ValueError("API schema")
            if total is None:total=n
            if total!=n:return None,"query_count_changed"
            if total>PAGES*PER_PAGE:return None,"page_cap"
            for v in rr:
                i=v.get("id")
                if not isinstance(i,int) or i in ids:raise ValueError("invalid ID/pagination")
                ids.add(i);rows.append(v)
            if len(rows)==total:return rows,"complete"
            if not rr or len(rows)>total:raise ValueError("incomplete page")
        return None,"page_cap"

def local_frame(xy,cat,lines):
    from pyproj import Transformer
    from shapely.geometry import Point
    from shapely.ops import transform,unary_union
    x,y=xy;tf=Transformer.from_crs(4326,f"+proj=aeqd +lat_0={y} +lon_0={x} +datum=WGS84 +units=m +no_defs",always_xy=True)
    gg=[(c,transform(tf.transform,g)) for c,g in lines]
    own=unary_union([g for c,g in gg if c==cat])
    other=unary_union([g for c,g in gg if c!=cat])
    allrail=unary_union([g for c,g in gg])
    p=Point(0,0)
    if own.is_empty or own.distance(p)>2:return None,"not_whole_surface_center"
    if not other.is_empty and other.distance(p)<200:return None,"competing_status_center"
    return (tf,own,other,allrail),"complete"

def accept(r,lf):
    from shapely.geometry import Point
    if r.get("obscured") is not False:return None,"obscured_or_unknown"
    if any(k not in r or r[k] not in (None,"open") for k in ("geoprivacy","taxon_geoprivacy")):return None,"privacy_not_confirmed"
    if r.get("quality_grade")!="research" or not r.get("photos"):return None,"quality_or_no_photo"
    date=r.get("observed_on")
    if not isinstance(date,str) or len(date)!=10 or not START<=date<=END:return None,"date"
    u=r.get("positional_accuracy")
    if not isinstance(u,(int,float)) or isinstance(u,bool) or not math.isfinite(u) or not 0<=u<=MAX_UNCERT:return None,"accuracy"
    g=r.get("geojson") or {};xy=g.get("coordinates")
    if g.get("type")!="Point" or not isinstance(xy,list) or len(xy)!=2 or not all(isinstance(x,(int,float)) and math.isfinite(x) for x in xy):return None,"geometry"
    t=r.get("taxon") or {};sp=t.get("name");anc=t.get("ancestor_ids")
    if t.get("rank")!="species" or t.get("is_active") is not True or not isinstance(sp,str) or not isinstance(anc,list) or ROOT not in anc:return None,"live_species_not_confirmed"
    o=(r.get("user") or {}).get("id")
    if not isinstance(o,int):return None,"observer_missing"
    tf,own,other,allrail=lf
    x,y=tf.transform(*xy)
    if not math.isfinite(x+y) or math.hypot(x,y)+u>RADIUS:return None,"outside_conservative_disk"
    p=Point(x,y)
    d=p.distance(own);a=p.distance(allrail);v=math.inf if other.is_empty else p.distance(other)
    if d+u<=NEAR and v-u>=200:zone="near"
    elif a-u>=FAR:zone="far"
    else:return None,"distance_gap_or_ambiguity"
    return (date[:7],o,norm(sp),zone),"eligible_"+zone

def summarize(records,known):
    counts={};g=collections.defaultdict(lambda:{"near":set(),"far":set()});ob={z:set() for z in ("near","far")};sp={z:set() for z in ob};n=collections.Counter()
    for month,o,s,z in records:
        n[z]+=1;ob[z].add(o);sp[z].add(s);g[month,o][z].add(s)
    paired=[(k,v) for k,v in g.items() if v["near"] and v["far"]]
    observers={k[1] for k,v in paired};pairedsp={z:set().union(*(v[z] for k,v in paired)) if paired else set() for z in ob}
    for z in ob:
        counts[z]={"records":n[z],"observers":len(ob[z]),"species":len(sp[z]),"known_edge_species":len(sp[z]&known),
                   "known_edge_coverage":len(sp[z]&known)/len(sp[z]) if sp[z] else None,
                   "paired_species":len(pairedsp[z]),"paired_known_edge_species":len(pairedsp[z]&known),
                   "paired_known_edge_coverage":len(pairedsp[z]&known)/len(pairedsp[z]) if pairedsp[z] else None}
    # Primary local feasibility gate on paired observer-month support, not a test of trait directions.
    gate=len(observers)>=3 and len(paired)>=5 and all(
        counts[z]["paired_known_edge_species"]>=5 and counts[z]["paired_known_edge_coverage"]>=.5 for z in ob)
    return {"zones":counts,"paired_observer_months":len(paired),"paired_observers":len(observers),"gate":gate}

def query(api,site,known,lf):
    try:rows,why=api.records(site)
    except Stop:raise
    except urllib.error.HTTPError as e:return {"status":"http_"+str(e.code)}
    except (ValueError,TimeoutError,urllib.error.URLError):return {"status":"query_failed"}
    if rows is None:return {"status":why}
    qa=collections.Counter();rec=[]
    for r in rows:
        q,k=accept(r,lf);qa[k]+=1
        if q is not None:rec.append(q)
    return {"status":"complete","query_records":len(rows),"qa":dict(qa),
            "primary_2023_25":summarize([r for r in rec if r[0][:4] in YEARS],known),
            "extended_2018_25":summarize(rec,known)}

def totals(out):
    result={}
    for label in ("primary_2023_25","extended_2018_25"):
        z={}
        for c in CATS:
            rr=[r["sites"][c][label] for r in out if label in r["sites"][c]]
            z[c]={"complete_queries":len(rr),"any_near":sum(v["zones"]["near"]["records"]>0 for v in rr),
                "any_far":sum(v["zones"]["far"]["records"]>0 for v in rr),
                "both_zones":sum(all(v["zones"][s]["records"]>0 for s in ("near","far")) for v in rr),
                "both_paired":sum(v["paired_observer_months"]>0 for v in rr),
                "site_gate":sum(v["gate"] for v in rr),
                "records":{s:sum(v["zones"][s]["records"] for v in rr) for s in ("near","far")},
                "paired_observer_months_sum":sum(v["paired_observer_months"] for v in rr)}
        z["both_status_gate_cells"]=sum(all(r["sites"][c].get(label,{}).get("gate",False) for c in CATS) for r in out)
        z["passes_min20_blocks"]=z["both_status_gate_cells"]>=20
        result[label]=z
    return result

def selftest():
    x=summarize([("2023-07",1,"a","near"),("2023-07",1,"a","far"),("2023-08",1,"b","near")],{"a"})
    assert x["paired_observer_months"]==1 and x["zones"]["near"]["paired_known_edge_species"]==1 and not x["gate"]
def main():
    p=argparse.ArgumentParser()
    for k in ("edge-scripts","helper-scripts","rail-dir","census","geometry","geometry-reference","private-points","habitat","biological","out"):
        p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();selftest()
    sys.path[:0]=[str(a.edge_scripts.resolve()),str(a.helper_scripts.resolve())]
    import analyze_global_unconditional_railkm_habitat as base
    import audit_world_railstatus_local_pair_support as geo
    from pyproj import Geod
    g=sat.read(a.geometry);orig=sat.read(a.geometry_reference);pts=sat.read(a.private_points)
    if g!=orig or pts["geometry_sha256"]!=sat.digest(a.geometry):raise ValueError("original selected geometry replay drift")
    g["_path"]=a.geometry_reference
    h=sat.read(a.habitat);b=sat.read(a.biological)
    selected=select(g,h,b,pts)
    paths=base.validate_files(a.rail_dir,sat.read(a.census))
    sites=[]
    for r in selected:
        for c,z in r["sites"].items():sites.append({"draw":z["site_id"],"lon":z["xy"][0],"lat":z["xy"][1],"eligible_surface":True})
    local,qa=geo.local_geometry(paths,sites)
    geod=Geod(ellps="WGS84");frames={};result=[];reasons=collections.Counter()
    for r in selected:
        rr={k:r[k] for k in ("cell","continent","block")};rr["sites"]={}
        x,y=(r["sites"][c]["xy"] for c in CATS)
        overlapping=abs(geod.inv(*x,*y)[2])<2*RADIUS+100
        for c,z in r["sites"].items():
            if overlapping:lf,why=None,"overlapping_status_disks"
            else:lf,why=local_frame(z["xy"],c,local.get(z["site_id"],[]))
            reasons[c+"|"+why]+=1
            rr["sites"][c]={"status":"not_queried" if lf is not None else why,"draw":z["draw"]}
            if lf is not None:frames[tuple(r["cell"]),c]=(z["xy"],lf)
        result.append(rr)
    print(json.dumps({"geometry_support":{"cells":len(result),"sites":len(frames),"reasons":dict(reasons),"local_geometry":qa}}),flush=True)
    known,receipt=trait_source();api=API();blocked=None
    for r in result:
        for c in CATS:
            k=tuple(r["cell"]),c
            if k not in frames:continue
            try:q=query(api,frames[k][0],known,frames[k][1])
            except Stop as e:blocked=str(e);break
            r["sites"][c].update(q)
        if blocked:break
    summ=totals(result)
    status={c:dict(collections.Counter(r["sites"][c]["status"] for r in result)) for c in CATS}
    out={"version":"local-butterfly-rail-support-v1","geometry_replay":True,"geometry_reasons":dict(reasons),"local_geometry_qa":qa,
        "trait_source":receipt,"api":{"requests":api.n,"stop_reason":blocked,"site_status":status},"support":summ,"cells":result,
        "limits":"Feasibility only. No CWM, trait direction, causal effect, abundance or occupancy fit. Live public API historical records are not frozen bulk snapshot. Explicit unobscured privacy fields, research photo, species active, <=30m uncertainty; only exact unique trait name matches. Observer-month record support is not standardized effort. Original 2026 mapped status, conservative whole-surface line classification. Incomplete query is missing, not zero. No raw GPS, observation/taxon/observer IDs or photographs exported."}
    sat.write(a.out,out)
    print(json.dumps({k:out[k] for k in ("geometry_reasons","trait_source","api","support")},allow_nan=False),flush=True)
if __name__=="__main__":main()
