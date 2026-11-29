#!/usr/bin/env python3
"""Independent BBL release intake: paired banding/encounter support.

Bounded public release acquisition. Count actual same-individual adjacent
grid displacements if the documented paired schema is available.
No ecological slope or raw individual data is published.
"""
import argparse, collections, csv, datetime as dt, hashlib, io, json, math
import pathlib, re, tempfile, zipfile
from urllib.parse import urlencode, urlsplit
from urllib.request import Request, urlopen
from urllib.error import HTTPError, URLError
from bbl_release_catalogue import inspect_distribution
from bbl_species_crosswalk import load_bbl_species, species_number
from pyproj import Transformer
from scan_fullworld_2025_iNat_plant_macro_grid_v369 import source_coarse_cell

DOI="10.5066/P1CCONUX"
TITLE="North American Bird Banding Program Dataset 1960-2026 retrieved 2026-07-15"
SB="https://www.sciencebase.gov/catalog/"
ITEM="6aa98c981ba49b8cd545a29f"
AV="https://raw.githubusercontent.com/BrentPease1/alan/34baf9b9241d3c2d55b92287412294cc128b0f72/data/traits/avonet.csv"
AVSHA="a8f0e0c889a05485f306029433cd45068836324e2bc6cf5b1ed8e34417f3d5fe"
MAX_FILE=1_500_000_000
MAX_TOTAL=3_000_000_000
W=200000
CATS=("active_normal","inactive_normal")
# Only official paired encounter field names. Do not guess unlabelled fields.
REQ={"B_BAND_NUM","B_SPECIES_ID","BANDING_DATE","ENCOUNTER_DATE",
     "B_LAT_DECIMAL_DEGREES","B_LON_DECIMAL_DEGREES",
     "E_LAT_DECIMAL_DEGREES","E_LON_DECIMAL_DEGREES",
     "B_COORD_PRECISION","E_COORD_PRECISION","E_HOW_OBTAINED_CODE"}
DATE_MIN=dt.date(2018,1,1)
DATE_MAX=dt.date(2025,12,31)

def get(url,cap):
    req=Request(url,headers={"User-Agent":"tetsu-ecology-source-intake/1.0","Accept":"application/json, text/plain, */*"})
    with urlopen(req,timeout=60) as r:
        b=r.read(cap+1)
        if len(b)>cap:raise ValueError("response exceeded bounded size")
        return b,{"bytes":len(b),"sha256":hashlib.sha256(b).hexdigest(),
                  "etag":r.headers.get("ETag"),"last_modified":r.headers.get("Last-Modified")}

def public_item(i):
    if not re.fullmatch("[0-9a-f]{24}",i):raise ValueError("invalid ScienceBase item ID")
    b,rc=get(SB+"item/"+i+"?format=json",15_000_000)
    q=json.loads(b)
    if q.get("id")!=i:raise ValueError("ScienceBase item ID mismatch")
    return q,rc

def release():
    receipts=[];errors=[];candidate=[]
    # Prefer official DOI resolver metadata; catalog identifier is independently
    # published in the USGS Science Data Catalog.
    try:
        b,rc=get("https://api.datacite.org/dois/"+DOI,3_000_000)
        a=json.loads(b)["data"]["attributes"]
        if a["doi"].lower()!=DOI.lower():raise ValueError("DOI mismatch")
        u=urlsplit(a["url"])
        if u.hostname not in ("sciencebase.gov","www.sciencebase.gov"):
            raise ValueError("DOI did not resolve to ScienceBase")
        i=re.search(r"/catalog/item/([0-9a-f]{24})(?:/|$)",u.path)
        if not i:raise ValueError("DOI landing path has no ScienceBase ID")
        candidate.append(i.group(1));receipts.append({"source":"DataCite DOI",**rc})
    except (HTTPError,URLError,ValueError,KeyError) as e:
        errors.append({"route":"DataCite DOI","type":type(e).__name__,"reason":str(e)[:140]})
    candidate.append(ITEM)
    root=None
    for i in dict.fromkeys(candidate):
        try:
            q,rc=public_item(i)
            title=" ".join(str(q.get("title","")).split())
            if title.casefold()!=TITLE.casefold():raise ValueError("release title mismatch")
            # Ensure the official release is the intended version, not a
            # different item or a superseded banding release.
            if DOI.lower() not in json.dumps(q).lower() and i not in candidate[:-1]:
                raise ValueError("release DOI absent in item metadata")
            root=q;receipts.append({"item":i,**rc});break
        except (HTTPError,URLError,ValueError,KeyError) as e:
            errors.append({"route":"ScienceBase item","item":i,"type":type(e).__name__,"reason":str(e)[:140]})
    if root is None:
        return None,[],receipts,errors
    # Entire direct child inventory, fixed cap; do not follow arbitrary links.
    items=[root]
    if root.get("hasChildren"):
        b,rc=get(SB+"items?"+urlencode({"parentId":root["id"],"format":"json","max":1000}),20_000_000)
        j=json.loads(b);ls=j["items"]
        if len(ls)!=int(j.get("total",len(ls))) or len(ls)>=1000:
            raise ValueError("incomplete child census")
        receipts.append({"source":"direct children",**rc})
        for x in ls:
            q,rr=public_item(x["id"])
            items.append(q);receipts.append({"item":q["id"],**rr})
    files=[]
    for item in items:
        for f in item.get("files",[]):
            name=str(f.get("name",""))
            try:n=int(f.get("size",-1))
            except (ValueError,TypeError):n=-1
            u=f.get("downloadUri") or f.get("url")
            files.append({"item":item["id"],"item_title":item.get("title"),"name":name,
                          "size":n,"download":u,"checksum":f.get("checksum"),
                          "candidate":bool(re.search(r"encounter|recaptur",name+" "+str(item.get("title","")),re.I)
                              and re.search(r"\.(zip|csv|txt|tab|tsv)$",name,re.I))})
    return root,files,receipts,errors

def norm(x):
    return " ".join(str(x or "").lower().replace("_"," ").split())

def traits():
    raw,rc=get(AV,10_000_000)
    if rc["sha256"]!=AVSHA:raise ValueError("AVONET source changed")
    rows=list(csv.DictReader(io.StringIO(raw.decode("utf-8-sig"))))
    if len(rows)!=11009:raise ValueError("AVONET source census changed")
    codebook, receipt = load_bbl_species()
    cols=set(rows[0])
    namefields = ["Species1"]
    if "Species1" not in cols:
        raise ValueError("AVONET scientific name field missing")
    z=collections.defaultdict(list)
    for r in rows:
        try:v=float(r["Hand-Wing.Index"]);h=float(r["Habitat.Density"]);m=float(r["Migration"])
        except (TypeError,ValueError):continue
        if not math.isfinite(v) or not 0<=v<=100 or h not in (1,2,3) or m not in (1,2,3):continue
        for n in {norm(r[k]) for k in namefields}:
            if n:z[n].append((r["Species1"],"low" if v<21 else "high",int(h),int(m)))
    return {code: z[norm(name)][0] for code, name in codebook.items()
            if len(z.get(norm(name), [])) == 1}, {"name_fields": namefields, "codebook": receipt}

def download(f,path):
    u=urlsplit(str(f["download"]))
    if u.scheme!="https" or not (u.hostname and (u.hostname in ("usgs.gov", "sciencebase.gov", "www.sciencebase.gov") or u.hostname.endswith(".usgs.gov"))):
        raise ValueError("not an authenticated official public USGS file URL")
    n=f["size"]
    if not 0<n<=MAX_FILE:raise ValueError("file outside frozen cap")
    h=hashlib.sha256();md5=hashlib.md5();sha1=hashlib.sha1();total=0
    req=Request(f["download"],headers={"User-Agent":"tetsu-ecology-source-intake/1.0"})
    with urlopen(req,timeout=120) as r,path.open("wb") as out:
        for b in iter(lambda:r.read(2**20),b""):
            total+=len(b)
            if total>n:raise ValueError("download exceeds published size")
            h.update(b);md5.update(b);sha1.update(b);out.write(b)
        receipt={"bytes":total,"sha256":h.hexdigest(),"etag":r.headers.get("ETag"),"last_modified":r.headers.get("Last-Modified")}
    if total!=n:raise ValueError("download size mismatch")
    checksum=f.get("checksum")
    if isinstance(checksum,dict):
        alg=str(checksum.get("type","")).lower().replace("-","")
        want=str(checksum.get("value","")).lower()
        if alg in ("sha256","sha1","md5") and want:
            if {"sha256":h,"sha1":sha1,"md5":md5}[alg].hexdigest()!=want:
                raise ValueError("published checksum mismatch")
            receipt["published_checksum_verified"]=True
    return receipt

def date(s):
    for fmt in ("%m/%d/%Y","%Y-%m-%d"):
        try:return dt.datetime.strptime(str(s).strip(),fmt).date()
        except ValueError:pass
    return None

def coord(row,side,tf):
    try:
        lat=float(row[side+"_LAT_DECIMAL_DEGREES"])
        lon=float(row[side+"_LON_DECIMAL_DEGREES"])
        code=int(float(row[side+"_COORD_PRECISION"]))
    except (ValueError,TypeError):return None
    if not all(math.isfinite(x) for x in (lat,lon)) or code not in (0,1,10) or not -90<=lat<=90 or not -180<=lon<=180:
        return None
    # Require the entire documented coordinate precision block to fall in
    # one coarse grid. Exact code is a point, not known zero GPS error.
    half=code/120
    keys={source_coarse_cell(lon+dx,lat+dy,tf,W) for dx in (-half,0,half) for dy in (-half,0,half)}
    return next(iter(keys)) if len(keys)==1 and None not in keys else None

def parse_member(fh,label,tf,mapping,earliest,qa):
    # A UTF-8/ASCII delimited release table; schema not guessed from values.
    txt=io.TextIOWrapper(fh,encoding="utf-8-sig",errors="strict",newline="")
    header=txt.readline(65536)
    if not header:return {"member":label,"status":"empty"}
    sep=max(("\t",",","|"),key=header.count)
    names=[x.strip().upper() for x in next(csv.reader([header],delimiter=sep))]
    if len(names)!=len(set(names)):raise ValueError("duplicate source columns")
    result={"member":label,"columns":names,"paired_schema":REQ<=set(names)}
    if not result["paired_schema"]:
        result["status"]="no documented paired schema";return result
    rr=csv.DictReader(txt,fieldnames=names,delimiter=sep)
    n=0
    for r in rr:
        n+=1;qa["paired_rows"]+=1
        if None in r or any(v is None for v in r.values()):raise ValueError("malformed paired encounter row")
        b,e=date(r["BANDING_DATE"]),date(r["ENCOUNTER_DATE"])
        if b is None or e is None or not DATE_MIN<=b<e<=DATE_MAX or not 1<=(e-b).days<=365:continue
        try:how=int(float(r["E_HOW_OBTAINED_CODE"]))
        except (ValueError,TypeError):continue
        if how!=66:continue # documented trapped and released in banding operations
        qa["live_recapture_in_window"]+=1
        src,dst=coord(r,"B",tf),coord(r,"E",tf)
        if src is None or dst is None:continue
        qa["precision_supported"]+=1
        if sum(abs(a-b) for a,b in zip(src,dst))!=1:continue
        qa["adjacent_displacements"]+=1
        key=str(r["B_BAND_NUM"]).strip()
        if not key:continue
        tr=mapping.get(species_number(r["B_SPECIES_ID"]))
        # Earliest eligible adjacent recapture per individual, irrespective
        # of status/trait outcome. Ties with conflicting destinations excluded.
        value=(e,b,src,dst,tr)
        old=earliest.get(key)
        if old is None or (e,b)<old[0][:2]:
            earliest[key]=(value,False)
        elif (e,b)==old[0][:2] and value!=old[0]:
            earliest[key]=(old[0],True)
    result.update(status="complete",rows=n)
    return result

def selftest():
    assert date("02/29/2020")==dt.date(2020,2,29)
    assert date("02/30/2020") is None
    assert "B_BAND_NUM" in REQ
    assert coord({"B_LAT_DECIMAL_DEGREES":"40","B_LON_DECIMAL_DEGREES":"-75","B_COORD_PRECISION":"7"},"B",Transformer.from_crs(4326,6933,always_xy=True)) is None

def run(edge, metadata_path=None):
    root,files,receipts,errors=release()
    summary={"version":"BBL-independent-movement-source-v1","doi":DOI,
             "metadata_receipts":receipts,"errors":errors,"release_verified":root is not None,
             "file_inventory":[{k:v for k,v in f.items() if k!="download"} for f in files]}
    if root is None:
        return dict(summary, status="release metadata blocked",
                    alternative_distributions=inspect_distribution(metadata_path))
    # No selective file choice by species or rail outcomes. If full selected
    # encounter/recapture file set exceeds cap, do not fit a partial cohort.
    candidates=[f for f in files if f["candidate"]]
    if not candidates or any(not 0<f["size"]<=MAX_FILE for f in candidates) or sum(f["size"] for f in candidates)>MAX_TOTAL:
        return dict(summary,status="encounter file census requires schema/size review",candidate_n=len(candidates))
    if edge["version"]!="railstatus-direct-grid-boundary-v1" or not edge["source_verified"]:
        raise ValueError("wrong frozen rail source")
    flags={c:{(tuple(x["a"]),tuple(x["b"])) for x in edge["edges"][str(W)][c]} for c in CATS}
    mapping,fields=traits()
    tf=Transformer.from_crs(4326,6933,always_xy=True)
    earliest={};qa=collections.Counter();file_results=[]
    with tempfile.TemporaryDirectory() as tmp:
        for i,f in enumerate(candidates):
            path=pathlib.Path(tmp,str(i))
            try:
                rc=download(f,path)
                members=[]
                if zipfile.is_zipfile(path):
                    with zipfile.ZipFile(path) as z:
                        for member in z.infolist():
                            if member.is_dir() or not re.search(r"\.(csv|txt|tab|tsv)$",member.filename,re.I):continue
                            if member.file_size>8_000_000_000:raise ValueError("uncompressed member exceeds cap")
                            with z.open(member) as fh:
                                members.append(parse_member(fh,member.filename,tf,mapping,earliest,qa))
                else:
                    with path.open("rb") as fh:
                        members.append(parse_member(fh,f["name"],tf,mapping,earliest,qa))
                file_results.append({"file":f["name"],"receipt":rc,"members":members})
            finally:
                path.unlink(missing_ok=True)
    if not any(m["status"]=="complete" for f in file_results for m in f["members"]):
        return dict(summary,status="downloaded but paired schema unavailable",files=file_results,AVONET_name_fields=fields)
    # The count is a feasibility diagnostic, not a relative movement rate:
    # there is no common risk set or recapture station effort adjustment yet.
    strata=collections.defaultdict(lambda:{"n":0,"species":set(),"blocks":set()})
    for value,tie in earliest.values():
        if tie:qa["ambiguous_earliest_ties"]+=1;continue
        e,b,src,dst,tr=value
        if src[0]//5!=dst[0]//5 or src[1]//5!=dst[1]//5:continue
        key=tuple(sorted((src,dst)))
        label=("both" if key in flags[CATS[0]] and key in flags[CATS[1]] else
            "active_only" if key in flags[CATS[0]] else "inactive_only" if key in flags[CATS[1]] else "neither")
        group=tr[1] if tr else "unmatched"
        a=strata[group,label];a["n"]+=1
        a["blocks"].add((src[0]//5,src[1]//5))
        if tr:a["species"].add(tr[0])
    return dict(summary,status="paired movement support counted",files=file_results,qa=dict(qa),
        AVONET_name_fields=fields,aggregate_support=[{"HWI":g,"crossing":c,"individuals":v["n"],"species":len(v["species"]),"blocks":len(v["blocks"])} for (g,c),v in sorted(strata.items())],
        limits=["2018–25 paired banding and live recapture within 365 days, earliest eligible adjacent displacement; not travel trajectory",
                "10/1-minute coordinate blocks fully inside a 200km cell; same 1000km block",
                "exact name matches only; HWI cutoff 21; raw records and individual IDs not exported",
                "no comparison of unadjusted counts as probabilities, no model until capture availability/effort can be estimated",
                "fixed 2026 rail map, not verified historical operation; North American independent source not global coverage",
                "USGS publication policy and bander attribution/permission requirements must be assessed before publication"])

def main():
    p=argparse.ArgumentParser();p.add_argument("--edges",type=pathlib.Path);p.add_argument("--out",type=pathlib.Path);p.add_argument("--self-test",action="store_true");a=p.parse_args()
    selftest()
    if a.self_test:return
    a.out.parent.mkdir(parents=True,exist_ok=True)
    try:r=run(json.loads(a.edges.read_text()), a.out.with_name("bbl_2026_published_metadata.xml"))
    except Exception as e:r={"version":"BBL-independent-movement-source-v1","doi":DOI,"status":"blocked or incomplete","error_type":type(e).__name__,"reason":str(e)[:250]}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(r,indent=2,allow_nan=False))
    print(json.dumps(r,allow_nan=False),flush=True)
    if r.get("status") != "paired movement support counted":
        raise SystemExit(1)
if __name__=="__main__":main()
