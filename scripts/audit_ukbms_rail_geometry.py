#!/usr/bin/env python3
"""UKBMS independent site support and rail exposure audit; no trait outcome fit."""
import argparse,collections,csv,hashlib,io,json,math,re,sys,zipfile
from pathlib import Path
import numpy as np
import audit_independent_butterfly_intake as intake
from audit_local_butterfly_rail_support import trait_source
CATS=("active_normal","inactive_normal","subway","tram_lightrail","other")
RADII=(2000,5000)
YEARS=(2023,2024)
BLOCK=50000
COUNTRIES={"england","scotland","wales"}
META={
"locations":{"member":"data/ukbmssitelocationdata2024.csv","bytes":491819,"rows":6082,"encoding":"cp1252","doc":"supporting-documents/ukbms_site_data_2024.docx","doc_sha":"e2cdb6d450633d816a4aafa26e2a2e1d46e346f150e56e305fb208d2da49433e","cols":["Site_Number","Site_Name","Gridreference","Easting","Northing","Length","Country","N_sections","N_yrs_surveyed","First_year_surveyed","Last_year_surveyed","Survey_type"]},
"indices":{"member":"data/ukbmssiteindices2024.csv","bytes":50756761,"rows":821300,"encoding":"utf-8-sig","doc":"supporting-documents/ukbms_site_indices_2024.docx","doc_sha":"a19404b67706d1cd37b66f56e52646549581b409e319d443a7aad6164ce79324","cols":["SITE_CODE","COUNTRY","SPECIES_CODE","SPECIES","COMMON_NAME","YEAR","SITE_INDEX"]}
}
def norm(s):return " ".join(s.strip().lower().split())
def write(p,z):
    p=Path(p);p.parent.mkdir(parents=True,exist_ok=True);p.write_text(json.dumps(z,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else (_ for _ in ()).throw(TypeError(type(x).__name__))))
def source(label,path):
    uid=intake.IDS[label];p=Path(path)/(label+".zip")
    receipt=intake.get("https://data-package.ceh.ac.uk/data/"+uid+".zip",p)
    if receipt["status"]!="downloaded" or not zipfile.is_zipfile(p):raise ValueError("public archive unavailable "+label)
    m=META[label]
    with zipfile.ZipFile(p) as z:
        raw=z.read(m["member"]);doc=z.read(m["doc"])
        if len(raw)!=m["bytes"] or hashlib.sha256(doc).hexdigest()!=m["doc_sha"]:raise ValueError("source member drift "+label)
    rr=csv.DictReader(io.StringIO(raw.decode(m["encoding"]),newline=""))
    if rr.fieldnames!=m["cols"]:raise ValueError("source columns drift")
    rows=list(rr)
    if len(rows)!=m["rows"] or any(None in r or any(v is None for v in r.values()) for r in rows):raise ValueError("source census drift")
    member_sha=hashlib.sha256(raw).hexdigest()
    expected={"locations":"1e3d7abb5a094c6a2d194038f7476034d78a514511dfef789088d24f0ede8ffd","indices":"fbfc45b590b10178cc084aa5017f63933b49dabdddbf3ee31db737f5b813d823"}[label]
    if member_sha!=expected:raise ValueError("CSV member changed after exact audit")
    return rows,dict(receipt,csv_sha256=member_sha,doc_sha256=m["doc_sha"],rows=len(rows))
def optional_number(x):
    if norm(x) in ("","na","nan","null"):return None
    v=float(x);return v if math.isfinite(v) else None
def precision(s):
    a=re.sub(r"\s+","",s.upper())
    m=re.fullmatch(r"[A-Z]{2}([0-9]{2,10})",a)
    if not m or len(m[1])%2:return None
    return 10**(5-len(m[1])//2)
def select(loc,idx,known):
    sites={int(r["Site_Number"]):r for r in loc}
    if len(sites)!=6082:raise ValueError("site key drift")
    ind=set();spec={};keyset={};annual=collections.defaultdict(dict);neg=collections.Counter();zero=0;country_mismatch=0
    duplicate=collections.Counter();conflicts=set();bad_names=set()
    for r in idx:
        s=int(r["SITE_CODE"]);y=int(r["YEAR"]);t=int(r["SPECIES_CODE"]);v=float(r["SITE_INDEX"]);name=norm(r["SPECIES"])
        ind.add(s)
        if t in spec and spec[t]!=name:bad_names.add(t)
        spec.setdefault(t,name)
        key=(s,y,t);payload=(norm(r["COUNTRY"]),name,v)
        if key in keyset:
            duplicate["extra_rows"]+=1
            if keyset[key]==payload:duplicate["identical_rows"]+=1
            else:
                duplicate["conflicting_rows"]+=1;conflicts.add((s,y))
            continue
        keyset[key]=payload
        if v<0:neg[str(v)]+=1
        if v==0:zero+=1
        if s not in sites or y not in YEARS:continue
        if norm(sites[s]["Country"])!=norm(r["COUNTRY"]):country_mismatch+=1;continue
        annual[s,y][name]=v
    common=set(sites)&ind
    if bad_names:raise ValueError("species code name conflict; no outcome fit")
    if len(ind)!=4910 or len(common)!=3752 or len(spec)!=60:raise ValueError("prior audited overlap drift")
    stages=collections.Counter();survey=collections.Counter();countries=collections.Counter();prec=collections.Counter()
    out=[]
    for ordinal,s in enumerate(sorted(sites)):
        r=sites[s];c=norm(r["Country"]);typ=norm(r["Survey_type"]);p=precision(r["Gridreference"])
        if s not in common:continue
        stages["shared_location_index"]+=1;survey[typ]+=1;countries[c]+=1;prec[str(p)]+=1
        if c not in COUNTRIES:continue
        stages["great_britain"]+=1
        if typ!="ukbms":continue
        stages["survey_type_ukbms"]+=1
        if p is None or p>100:continue
        stages["grid_reference_100m_or_finer"]+=1
        L=optional_number(r["Length"]);nsec=optional_number(r["N_sections"])
        if L is None or not 60<=L<=4000 or nsec is None or nsec<2:continue
        stages["known_length_60_to_4000_and_sections_ge2"]+=1
        if any((s,y) in conflicts for y in YEARS):
            stages["excluded_conflicting_recent_site_year"]+=1;continue
        counts={}
        for y in YEARS:
            q=annual.get((s,y),{});valid={k for k,v in q.items() if v>0};recorded={k for k,v in q.items() if v>0 or v==-2}
            counts[str(y)]={"positive":len(valid),"known":len(valid&known),"recorded_including_minus2":len(recorded),"known_recorded_including_minus2":len(recorded&known)}
        if not all(z["positive"]>=8 and z["known"]>=5 and z["known"]>=.5*z["positive"] for z in counts.values()):continue
        stages["common_years_positive_index_multispecies_gate"]+=1
        x=float(r["Easting"]);y=float(r["Northing"])
        if not (0<=x<=700000 and 0<=y<=1300000):raise ValueError("unexpected GB coordinate")
        out.append({"ordinal":ordinal,"country":c,"block":[int(x//BLOCK),int(y//BLOCK)],"x":x,"y":y,"length_m":L,"sections":int(nsec),"precision_m":p,"counts":counts})
    qa={"site_location_n":len(sites),"index_sites_n":len(ind),"shared_sites":len(common),"unlocated_index_sites":len(ind-common),"species_codes":len(spec),
        "species_names_exact_trait_known":sum(v in known for v in spec.values()),"duplicate_key_audit":dict(duplicate),"conflicting_site_years_all":len(conflicts),"conflicting_recent_shared_site_years":sum(s in common and y in YEARS for s,y in conflicts),"species_codes_with_name_conflicts":len(bad_names),"negative_codes":dict(neg),"zero_rows":zero,"recent_shared_country_mismatch_rows":country_mismatch,
        "shared_by_survey_type":dict(survey),"shared_by_country":dict(countries),"shared_by_grid_precision_m":dict(prec),"stages":dict(stages),
        "selected_sites":len(out),"selected_blocks":len({tuple(r["block"]) for r in out}),"selected_by_country":dict(collections.Counter(r["country"] for r in out))}
    return out,qa
def rail_index(paths,status,base,rows):
    from shapely import wkb
    from shapely.geometry import box
    from shapely.ops import transform
    from shapely.strtree import STRtree
    from pyproj import Transformer
    tf=Transformer.from_crs(4326,27700,always_xy=True)
    rev=Transformer.from_crs(27700,4326,always_xy=True)
    if not rows:return [],[],{"status":"no_eligible_sites"}
    ext=box(min(r["x"] for r in rows)-5500,min(r["y"] for r in rows)-5500,max(r["x"] for r in rows)+5500,max(r["y"] for r in rows)+5500)
    # Conservative full GB geographic prefilter; assert all selected sites inside.
    gb=box(-9.5,49,3.5,62)
    for r in rows:
        lon,lat=rev.transform(r["x"],r["y"])
        if not (-9.4<lon<3.4 and 49.1<lat<61.9):raise ValueError("GB site outside geographic audit frame")
    count=collections.Counter();geoms=[];labels=[];whole=[];n=0
    for row in base.stream_source_rails(paths):
        n+=1;c=base.category(row)
        if c in base.CATEGORIES:count[c]+=1
        else:c="other"
        shape=wkb.loads(bytes(row["geometry"]))
        if shape.geom_type!="LineString" or shape.is_empty:raise ValueError("invalid source geometry")
        x0,y0,x1,y1=shape.bounds
        if x1-x0>180 or x1<gb.bounds[0] or x0>gb.bounds[2] or y1<gb.bounds[1] or y0>gb.bounds[3]:continue
        p=transform(tf.transform,shape)
        if p.is_empty or not all(math.isfinite(v) for v in p.bounds):raise ValueError("invalid GB projection")
        if not p.intersects(ext):continue
        geoms.append(p);labels.append(c)
        whole.append(bool(c in CATS[:2] and base.whole_surface(row,c)))
    if n!=2054855 or any(count[c]!=status["segments"][c] for c in base.CATEGORIES):raise ValueError("original full census segment count drift")
    return geoms,labels,{"source_rows":n,"source_counts":dict(count),"local_candidate_segments":len(geoms),"local_by_class":dict(collections.Counter(labels)),"whole_surface_candidates":sum(whole)}
def attach(rows,geoms,labels):
    from shapely.geometry import Point
    from shapely.strtree import STRtree
    if not rows:return []
    tree=STRtree(geoms);out=[]
    for r in rows:
        p=Point(r["x"],r["y"]);b=p.buffer(max(RADII),quad_segs=32)
        ids=list(tree.query(b,predicate="intersects"))
        nearest={c:float(min((p.distance(geoms[i]) for i in ids if labels[i]==c),default=math.inf)) for c in CATS}
        rad={}
        for R in RADII:
            buf=p.buffer(R,quad_segs=32);tot=collections.Counter()
            for i in ids:
                if geoms[i].intersects(buf):tot[labels[i]]+=float(geoms[i].intersection(buf).length)/1000
            rad[str(R)]={c:tot[c] for c in CATS}
        if any(rad["2000"][c]>rad["5000"][c]+1e-8 for c in CATS):raise ValueError("radius nesting")
        out.append({**{k:v for k,v in r.items() if k not in ("x","y")},"rail_km":rad,
            "nearest_within5km_m":{c:(v if v<=5000 else None) for c,v in nearest.items()}})
    return out
def support(rows):
    groups=collections.defaultdict(list)
    for r in rows:groups[tuple(r["block"])].append(r)
    use={k:v for k,v in groups.items() if len(v)>=2}
    kept=[r for v in use.values() for r in v]
    def cls(r,R):
        a,b=(r["rail_km"][R][c]>0 for c in CATS[:2])
        return "both" if a and b else "active_only" if a else "inactive_only" if b else "neither"
    out={"sites":len(rows),"blocks":len(groups),"within_block_sites":len(kept),"within_block_blocks":len(use),"by_radius":{}}
    for R in map(str,RADII):
        var={c:sum(bool(np.ptp([r["rail_km"][R][c] for r in v])>1e-8) for v in use.values()) for c in CATS}
        raw={c:sum(r["rail_km"][R][c]>0 for r in rows) for c in CATS}
        classes=collections.Counter(cls(r,R) for r in kept)
        paired=sum({"active_only","inactive_only"}<={cls(r,R) for r in v} for v in use.values())
        # Primary design support, not a statistical power result.
        gate=len(kept)>=100 and len(use)>=20 and min(var[c] for c in CATS[:2])>=20
        out["by_radius"][R]={"any_length_sites":raw,"within_block_status_classes":dict(classes),"varying_blocks":var,
            "blocks_with_active_only_and_inactive_only":paired,"passes_continuous_exposure_gate":gate}
    return out
def main():
    p=argparse.ArgumentParser()
    for k in ("edge-scripts","helper-scripts","rail-dir","census","status","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();sys.path[:0]=[str(a.edge_scripts.resolve()),str(a.helper_scripts.resolve())]
    import analyze_global_unconditional_railkm_habitat as base
    path=Path("source/ukbms");path.mkdir(parents=True,exist_ok=True)
    loc,lr=source("locations",path);idx,ir=source("indices",path);known,tr=trait_source()
    rows,qa=select(loc,idx,known)
    print(json.dumps({"ukbms_support":qa,"source_receipts":{"locations":lr,"indices":ir},"trait_source":tr},allow_nan=False),flush=True)
    status=json.loads(a.status.read_text());assert status["source_Overture_release"]==base.SOURCE_RELEASE
    paths=base.validate_files(a.rail_dir,json.loads(a.census.read_text()))
    geoms,labels,geo=rail_index(paths,status,base,rows)
    measured=attach(rows,geoms,labels)
    res=support(measured)
    out={"version":"ukbms-rail-geometry-support-v1","source_receipts":{"locations":lr,"indices":ir},"trait_source":tr,"support":qa,"geometry":geo,"result":res,"sites":measured,
        "attribution":"Contains UK Butterfly Monitoring Scheme (UKBMS) data © copyright and database right Butterfly Conservation, the UK Centre for Ecology & Hydrology, British Trust for Ornithology, and the Joint Nature Conservation Committee.",
        "limits":"No trait direction or CWM estimated. Public route center, not exact transect. UKBMS label may include targeted surveys; multispecies support does not guarantee standard effort. -2 is recorded but invalid index; missing/zero not inferred as absence. EPSG27700 circular projected rail length within 2/5km of public center, mapped status in 2026, not verified 2023/24 operation. No road or habitat controls yet. Outcome support filter, not probability sample. Coarse block and deterministic ordinal only, no coordinates or IDs exported."}
    write(a.out,out);print(json.dumps({"geometry":geo,"rail_support":res},allow_nan=False),flush=True)
if __name__=="__main__":main()
