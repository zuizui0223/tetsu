#!/usr/bin/env python3
"""Independent historical rail-GIS source intake, before any ecological fit.
Denmark: official university ZIP (CC BY). Canada: public Borealis V2 metadata
and publisher checksum. No guessing at closure-field meaning; no coordinates,
route names or raw source tables exported.
"""
import argparse,collections,datetime,hashlib,io,json,math,pathlib,re,urllib.request,urllib.parse,zipfile
import shapefile
from pyproj import CRS,Transformer
from shapely.geometry import shape
from shapely.ops import transform
DENMARK="https://researchprofiles.ku.dk/files/384959110/jernbane_historisk_v05maj2013.zip"
CANADA="https://borealisdata.ca"
PID="doi:10.5683/SP2/UCCFVQ"
YEARS={1985,1990,1995,*range(2000,2023)}

def fetch(url,limit):
    req=urllib.request.Request(url,headers={"User-Agent":"tetsu-research-source-audit/1.0","Accept":"*/*"})
    with urllib.request.urlopen(req,timeout=45) as r:
        if urllib.parse.urlsplit(r.url).scheme!="https":raise ValueError("Non-HTTPS redirect")
        data=r.read(limit+1)
        if len(data)>limit:raise ValueError("Source exceeded bounded read")
        return data,{"bytes":len(data),"sha256":hashlib.sha256(data).hexdigest(),"content_type":r.headers.get("Content-Type"),"last_modified":r.headers.get("Last-Modified")}

def year(v):
    if isinstance(v,(datetime.date,datetime.datetime)):return v.year if 1800<=v.year<=2026 else None
    try:
        f=float(v)
        if math.isfinite(f) and f.is_integer() and 1800<=f<=2026:return int(f)
    except (ValueError,TypeError,OverflowError):pass
    if isinstance(v,str):
        m=re.fullmatch(r"\s*((?:18|19|20)\d{2})[-/]\d{1,2}[-/]\d{1,2}\s*",v)
        if m and int(m.group(1))<=2026:return int(m.group(1))
    return None

def epochs(y):
    a=[x for x in YEARS if x<y and x-5 in YEARS]
    b=[x for x in YEARS if x>y and x+5 in YEARS]
    return bool(a and b)

def audit_zip(raw):
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        if z.testzip() is not None:raise ValueError("ZIP CRC failure")
        files={n.lower():n for n in z.namelist() if not n.startswith("__MACOSX/")}
        layers=[]
        for db in sorted(n for n in files if n.endswith(".dbf")):
            stem=db[:-4]
            if not all(stem+"."+e in files for e in ("shp","shx","prj")):continue
            parts={e:z.read(files[stem+"."+e]) for e in ("shp","shx","prj","dbf")}
            encs=["utf-8","cp1252","latin-1"]
            if stem+".cpg" in files:
                cpg=z.read(files[stem+".cpg"]).decode("ascii","replace").strip().lower()
                encs=({"65001":["utf-8"],"1252":["cp1252"]}.get(cpg,[cpg]))+encs
            for enc in encs:
                try:
                    rd=shapefile.Reader(shp=io.BytesIO(parts["shp"]),shx=io.BytesIO(parts["shx"]),dbf=io.BytesIO(parts["dbf"]),encoding=enc)
                    rows=list(rd.iterShapeRecords());fields=rd.fields[1:];break
                except (UnicodeError,LookupError):continue
            else:raise ValueError("DBF encoding unavailable")
            fs=[f[0] for f in fields]
            if not rows:raise ValueError("Empty source layer")
            date_stats={}
            for i,f in enumerate(fs):
                v=[x.record[i] for x in rows];ys=collections.Counter(y for x in v if (y:=year(x)) is not None)
                # Numeric year-like fields and textual date candidates retained
                # for a subsequent semantic review, not asserted closure years.
                date_name=bool(re.search(r"year|date|open|clos|abandon|from|until|end|start|nedl|åbn|aabn|gods|pass|drift|aar|år|\bto\b",f,re.I))
                if date_name or ys:
                    date_stats[f]={"nonblank":sum(x is not None and str(x).strip() not in ("","0","0.0") for x in v),"year_like_n":sum(ys.values()),"distinct_years":len(ys),"year_counts":dict(sorted(ys.items())),"GLC_four_epoch_candidate_features":sum(n for y,n in ys.items() if epochs(y)),"iNat_2020_2023_calendar_candidate_features":sum(n for y,n in ys.items() if 2020<=y<=2023),"other_nonblank_n":sum(x is not None and str(x).strip() not in ("","0","0.0") and year(x) is None for x in v)}
            cr=CRS.from_wkt(parts["prj"].decode("utf-8-sig","replace"))
            tf=Transformer.from_crs(cr,6933,always_xy=True)
            types=collections.Counter();bad=0;lengths=[]
            for x in rows:
                try:
                    g=shape(x.shape.__geo_interface__);types[g.geom_type]+=1
                    if g.is_empty or not g.is_valid:bad+=1;continue
                    if g.geom_type in ("LineString","MultiLineString"):
                        v=transform(tf.transform,g).length/1000
                        if not math.isfinite(v) or v<=0:bad+=1;continue
                        lengths.append(v)
                except Exception:bad+=1
            layers.append({"layer":pathlib.PurePosixPath(stem).name,"rows":len(rows),"geometry_types":dict(types),"invalid_geometry":bad,"approx_equal_area_length_sum_km":sum(lengths),"fields":[{"name":f[0],"type":f[1],"width":f[2],"precision":f[3]} for f in fields],"date_fields":date_stats,"encoding":enc,"crs":cr.to_string(),"member_sha256":{k:hashlib.sha256(v).hexdigest() for k,v in parts.items()}})
        if not layers:raise ValueError("No complete shapefile layers")
        return layers

def denmark():
    raw,receipt=fetch(DENMARK,3_000_000)
    return {"status":"source_audited","source":DENMARK,"receipt":receipt,"layers":audit_zip(raw),"semantics":"Fertner 2013: passenger-service dates and partly freight-service cessation; digitized approximately. Date-like fields require source interpretation; no all-train cessation asserted."}

def canada():
    url=CANADA+"/api/datasets/:persistentId/versions/2.0?"+urllib.parse.urlencode({"persistentId":PID})
    data,receipt=fetch(url,4_000_000);j=json.loads(data)
    v=j.get("data",{})
    if j.get("status")!="OK" or v.get("versionNumber")!=2 or v.get("versionMinorNumber")!=0:raise ValueError("Borealis V2.0 not verified")
    files=v.get("files",[])
    matches=[f for f in files if f.get("dataFile",{}).get("filename","").lower()=="hr_rails_new.zip"]
    if len(matches)!=1:raise ValueError("Published line file not uniquely identified")
    f=matches[0];df=f["dataFile"]
    if f.get("restricted") or df.get("restricted"):raise ValueError("Restricted file, do not access")
    checksum=df.get("checksum",{});alg=checksum.get("type","").lower().replace("-","")
    if alg not in ("md5","sha1","sha256","sha512") or not checksum.get("value"):raise ValueError("No supported publisher checksum")
    raw,rc=fetch(CANADA+"/api/access/datafile/"+str(df["id"]),5_000_000)
    if hashlib.new(alg,raw).hexdigest().lower()!=checksum["value"].lower():raise ValueError("Publisher checksum mismatch")
    if df.get("filesize") is not None and len(raw)!=df["filesize"]:raise ValueError("Publisher file size mismatch")
    return {"status":"source_audited","source":PID,"metadata":receipt,"file_receipt":rc,"publisher_checksum":checksum,"version":"2.0","license":v.get("license"),"layers":audit_zip(raw),"semantics":"Historical line activity dates; no assumption that final company/record date is closure. Underlying ESRI-derived rights require confirmation before redistribution."}

def selftest():
    assert year(1988)==1988 and year("2020-01-01")==2020 and year(0) is None and year("unknown") is None
    assert epochs(2016) and not epochs(2017) and not epochs(1985)
    print("calendar and parsing tests passed",flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument("--source",choices=("denmark","canada"));p.add_argument("--out",type=pathlib.Path);p.add_argument("--selftest",action="store_true")
    a=p.parse_args();selftest()
    if a.selftest:return
    if not a.source or not a.out:p.error("source and out required")
    try:result={"denmark":denmark,"canada":canada}[a.source]()
    except Exception as e:result={"status":"blocked","error_type":type(e).__name__,"error":str(e)[:500]}
    result.update(dataset=a.source,version_id="independent-historical-rail-intake-v1",limits=["Attribute/source feasibility only, not independent closure-event census.","Year-like values may be opening, ownership, passenger service or other dates.","No ecology, no satellite outcome, no raw geometry or individual records exported."])
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(result,indent=2,allow_nan=False),encoding="utf8");print(json.dumps(result,allow_nan=False),flush=True)
if __name__=="__main__":main()
