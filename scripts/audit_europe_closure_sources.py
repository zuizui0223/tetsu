#!/usr/bin/env python3
"""Public source intake only: no event-date imputation, no geometry or species inference."""
import argparse, collections, datetime, hashlib, io, json, re, urllib.parse, zipfile
from pathlib import Path
import requests
from bs4 import BeautifulSoup
from openpyxl import load_workbook

EDJ="https://www.europeandatajournalism.eu/cp_dataset/and-then-there-were-no-railway-lines-left/"
AT="https://www.johannes-strommer.com/eisenbahn/karten-von-eingestellten-bahnstrecken/"
WINDOW=set(range(2020,2024))
HEADERS={"User-Agent":"tetsu-academic-source-audit/1.0"}
def host_allowed(url, hosts):
    p=urllib.parse.urlsplit(url)
    return p.scheme=="https" and not p.username and not p.password and any(p.hostname==h or (h=="googleusercontent.com" and p.hostname and p.hostname.endswith("."+h)) for h in hosts)
def get(url,hosts,limit):
    for _ in range(6):
        if not host_allowed(url,hosts):raise ValueError("unexpected public redirect host")
        with requests.get(url,headers=HEADERS,timeout=(10,35),stream=True,allow_redirects=False) as r:
            if r.is_redirect or r.is_permanent_redirect:
                url=urllib.parse.urljoin(url,r.headers["Location"]);continue
            r.raise_for_status()
            chunks=[];n=0
            for chunk in r.iter_content(65536):
                n+=len(chunk)
                if n>limit:raise ValueError("byte budget exceeded")
                chunks.append(chunk)
            raw=b"".join(chunks)
            return raw,{"url":url,"bytes":n,"sha256":hashlib.sha256(raw).hexdigest(),"content_type":r.headers.get("Content-Type"),"last_modified":r.headers.get("Last-Modified")}
    raise ValueError("redirect limit exceeded")
def links(html):
    soup=BeautifulSoup(html,"html.parser")
    candidates={}
    for a in soup.find_all("a",href=True):
        href=urllib.parse.urljoin(EDJ,a["href"])
        p=urllib.parse.urlsplit(href)
        if p.scheme!="https" or p.hostname!="docs.google.com":continue
        m=re.match(r"^/spreadsheets/d/(e/)?([A-Za-z0-9_-]{20,})(?:/|$)",p.path)
        if not m:continue
        key=(bool(m[1]),m[2])
        candidates[key]=href
    return candidates
def export(key):
    pub,id=key
    return f"https://docs.google.com/spreadsheets/d/{'e/' if pub else ''}{id}/"+("pub?output=xlsx" if pub else "export?format=xlsx")
def exact_year(x):
    if isinstance(x,(datetime.date,datetime.datetime)):return x.year
    if isinstance(x,bool):return None
    if isinstance(x,(int,float)) and x==int(x) and 1800<=x<=2026:return int(x)
    if isinstance(x,str):
        t=x.strip()
        if re.fullmatch(r"(18|19|20)\d{2}",t):return int(t)
        for f in ("%Y-%m-%d","%d.%m.%Y","%d/%m/%Y"):
            try:return datetime.datetime.strptime(t,f).year
            except ValueError:pass
    return None
def safe(x):
    if x is None:return None
    t=str(x)
    return t[:180]
def workbook(raw):
    if not zipfile.is_zipfile(io.BytesIO(raw)):raise ValueError("not an XLSX zip")
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        if len(z.namelist())>10000 or sum(i.file_size for i in z.infolist())>100_000_000:raise ValueError("workbook unpack budget")
    w=load_workbook(io.BytesIO(raw),read_only=True,data_only=True)
    sheets=[]
    for sh in w:
        if (sh.max_row or 0)>100000 or (sh.max_column or 0)>256:raise ValueError("worksheet dimension budget")
        first=[];n=0;yearcols=collections.defaultdict(collections.Counter);nonempty=collections.Counter()
        for i,row in enumerate(sh.iter_rows(values_only=True),1):
            if i>100000 or len(row)>256:raise ValueError("row/column budget")
            if not any(x is not None and str(x).strip() for x in row):continue
            n+=1
            if len(first)<4:first.append({"row":i,"cells":[safe(x) for x in row[:24]]})
            for j,x in enumerate(row,1):
                if x is not None and str(x).strip():nonempty[str(j)]+=1
                y=exact_year(x)
                if y is not None:yearcols[str(j)][y]+=1
        sheets.append({"sheet":sh.title,"nonempty_rows":n,"first_nonempty_rows_schema_preview":first,"nonempty_cells_by_col":dict(nonempty),
            "exact_year_cells_by_column_NOT_events":{j:dict(sorted(c.items())) for j,c in yearcols.items()},
            "recent_year_cells_by_column_NOT_events":{j:sum(c[y] for y in WINDOW) for j,c in yearcols.items()}})
    w.close()
    return sheets
def edj():
    raw,rc=get(EDJ,{"www.europeandatajournalism.eu","europeandatajournalism.eu"},5_000_000)
    candidates=links(raw)
    out={"page":rc,"sheet_candidates":[v for v in candidates.values()],"n_unique_sheet_links":len(candidates)}
    if len(candidates)!=1:return dict(out,status="unresolved sheet link; no guessing")
    url=export(next(iter(candidates)))
    try:
        data,receipt=get(url,{"docs.google.com","drive.google.com","googleusercontent.com"},20_000_000)
        out.update(workbook_receipt=receipt,sheets=workbook(data),status="workbook schema inspected")
        out["same_xlsx_bytes_as_first_run"]=receipt["sha256"]=="471cf228d27e6c8dc33830308fd8a5a2be82636a65b4bc750ca61f2d37eb2b0e"
        out["paired_row_audit"]=paired_rows(data)
    except Exception as e:out.update(status="workbook retrieval or schema blocked",error_type=type(e).__name__,reason=str(e)[:200])
    return out
def austria():
    raw,rc=get(AT,{"www.johannes-strommer.com","johannes-strommer.com"},5_000_000)
    soup=BeautifulSoup(raw,"html.parser")
    def norm(t):return " ".join(t.replace("\u00ad","").split()).casefold()
    heads=[h for h in soup.find_all(["h2","h3"]) if "liste aller stillgelegten eisenbahnlinien in österreich" in norm(h.get_text(" ",strip=True))]
    if len(heads)!=1:return {"status":"list header not unique","page":rc,"n_headers":len(heads)}
    rows=[];seen=set()
    for el in heads[0].find_all_next(["h2","li"]):
        if el.name=="h2" and "benachbart" in norm(el.get_text(" ",strip=True)) and "ausland" in norm(el.get_text(" ",strip=True)):break
        if el.find("li") is not None:continue
        t=norm(el.get_text(" ",strip=True))
        if t and t not in seen:
            seen.add(t);rows.append(t)
    recent=[t for t in rows if any(re.search(r"\b"+str(y)+r"\b",t) for y in WINDOW)]
    # Date strings may denote removal, re-opening or other transitions. No event counts inferred.
    return {"page":rc,"status":"public list text audit only","n_unique_list_items_in_section":len(rows),
        "recent_year_mention_items_NOT_events":len(recent),
        "recent_year_mentions_by_year_NOT_events":{str(y):sum(bool(re.search(r"\b"+str(y)+r"\b",t)) for t in rows) for y in sorted(WINDOW)},
        "limits":"Includes links, different rail types, ambiguous dates, removal/reuse and changed alignments; not independent closure census. Author caveat on completeness. Geometry not downloaded."}

def paired_rows(raw):
    import statistics
    w=load_workbook(io.BytesIO(raw),read_only=True,data_only=True)
    out={}
    for name,expected in (("Austria",34),("Hungary",11),("Czechia",5),("Hungary passenger lines-ended",35)):
        sh=w[name]
        rows=sh.iter_rows(values_only=True);header=next(rows)
        h={str(v).strip().lower().replace("_"," "):i for i,v in enumerate(header) if v is not None}
        reason=next((v for v in ("reason of closure","reason for closure") if v in h),None)
        passenger=name.endswith("lines-ended")
        cols={"section name","km","wave","closed from"} if passenger else {"section name","km","formal closure year","last passenger year","years between"}
        if not reason or not cols.issubset(h):raise ValueError("unexpected named columns: "+name)
        rr=[]
        for row in rows:
            def val(k):return row[h[k]] if h[k]<len(row) else None
            km=val("km");section=val("section name")
            if isinstance(km,(int,float)) and not isinstance(km,bool) and km>0 and isinstance(section,str) and section.strip() and val(reason) not in (None,""):
                rr.append({k:val(k) for k in cols|{reason}})
        if len(rr)!=expected:raise ValueError("unexpected source section row count "+name+": "+str(len(rr)))
        if passenger:
            wave=collections.Counter(exact_year(r["wave"]) for r in rr)
            if None in wave:raise ValueError("unknown source wave")
            date_disagreement=sum(exact_year(r["closed from"])!=exact_year(r["wave"]) for r in rr)
            out[name]={"section_rows":len(rr),"wave_years":dict(sorted(wave.items())),
                "recent_wave_rows":sum(wave[y] for y in WINDOW),"distinct_recent_wave_years":sum(y in WINDOW for y in wave),"date_vs_wave_disagreements":date_disagreement,
                "limits":"Passenger stops/suspensions, not all train cessation or independent policy events"}
            continue
        fy=collections.Counter();py=collections.Counter();lags=[];discord=0;legal_recent=0;recent_old=0;recent_unknown=0;recent_both=0
        for r in rr:
            a=exact_year(r["formal closure year"]);b=exact_year(r["last passenger year"]);d=r["years between"]
            if a is not None:fy[a]+=1
            if b is not None:py[b]+=1
            if a in WINDOW:
                legal_recent+=1
                if b is None:recent_unknown+=1
                elif b in WINDOW:recent_both+=1
                elif b<min(WINDOW):recent_old+=1
            if a is not None and b is not None:
                if a<b:raise ValueError("negative year gap: "+name)
                lags.append(a-b)
                if not isinstance(d,(int,float)) or d!=a-b:discord+=1
        out[name]={"section_rows":len(rr),"known_formal_year":sum(fy.values()),"known_last_passenger_year":sum(py.values()),
            "paired_year_rows":len(lags),"lag_median_years":statistics.median(lags) if lags else None,
            "lag_range_years":[min(lags),max(lags)] if lags else None,
            "reported_lag_disagreements":discord,"recent_formal_rows":legal_recent,"recent_last_passenger_rows":sum(py[y] for y in WINDOW),
            "recent_formal_rows_with_old_passenger_stop":recent_old,"recent_formal_rows_with_unknown_passenger_year":recent_unknown,
            "recent_formal_rows_with_recent_passenger_stop":recent_both}
    w.close()
    return out
def france():
    base="https://ressources.data.sncf.com/api/explore/v2.1/catalog/datasets/lignes-par-statut"
    hosts={"ressources.data.sncf.com","data.sncf.com"}
    meta,mr=get(base,hosts,3_000_000);m=json.loads(meta)
    raw,rc=get(base+"/exports/json",hosts,30_000_000);rows=json.loads(raw)
    if not isinstance(rows,list) or len(rows)!=1638:raise ValueError("published 1638-record census not reproduced")
    if not all(isinstance(r,dict) and "statut" in r and "code_ligne" in r for r in rows):raise ValueError("named source columns unavailable")
    declared=m.get("metas",{}).get("default",{}).get("records_count")
    if declared is not None and int(declared)!=len(rows):raise ValueError("source metadata record count mismatch")
    seen={};by=collections.defaultdict(list)
    for r in rows:
        v=json.dumps(r,sort_keys=True,ensure_ascii=False,separators=(",",":"))
        if v in seen:seen[v]+=1
        else:seen[v]=1
        by[str(r.get("statut") or "UNKNOWN")].append(r)
    keys=sorted(set().union(*(r.keys() for r in rows)))
    shapes=[k for k in keys if any(isinstance(r.get(k),dict) and (r[k].get("type") in ("LineString","MultiLineString") or isinstance(r[k].get("geometry"),dict)) for r in rows)]
    def geom(r):
        for k in shapes:
            x=r.get(k)
            if not isinstance(x,dict):continue
            g=x.get("geometry",x)
            if isinstance(g,dict) and g.get("type") in ("LineString","MultiLineString") and isinstance(g.get("coordinates"),list) and g["coordinates"]:return True
        return False
    return {"status":"source state census only","metadata_receipt":mr,"export_receipt":rc,"record_count":len(rows),"declared_records_count":declared,"exact_duplicate_extra_rows":sum(x-1 for x in seen.values()),"fields":keys,"line_geometry_fields":shapes,
        "state_counts":{k:{"records":len(v),"distinct_nonblank_line_codes":len({str(r["code_ligne"]) for r in v if r["code_ligne"] not in (None,"")}),"records_with_nonempty_line_geometry":sum(geom(r) for r in v)} for k,v in sorted(by.items())},
        "limits":"Administrative state as of source extraction, not verified all-train operations or closure dates. Nonempty geometry is not validated geometric length or independent events. No trait fitting; different status labels not pooled."}

def attempt(fn):
    try:return fn()
    except Exception as e:return {"status":"blocked","error_type":type(e).__name__,"reason":str(e)[:200]}
def selftest():
    sample='<a href="https://docs.google.com/spreadsheets/d/abcdefghijklmnopqrstuvwxyz/edit#gid=0">Download</a><a href="https://docs.google.com/spreadsheets/d/abcdefghijklmnopqrstuvwxyz/edit#gid=1">second</a>'
    assert len(links(sample))==1
    assert export(next(iter(links(sample)))).endswith("/export?format=xlsx")
    assert exact_year("2023")==2023 and exact_year("2020–2023") is None and exact_year("16.11.2026")==2026
    assert exact_year(True) is None
    assert not host_allowed("https://docs.google.com.evil.example/a",{"docs.google.com"})
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--out",type=Path,default=Path("results/railstatus/europe_closure_source_intake.json"));a=p.parse_args()
    selftest()
    if not a.self_test:
        result={"version":"europe-source-intake-v2","edjnet":attempt(edj),"austria":attempt(austria),"france_sncf":attempt(france),
            "limits":["EDJNet passenger stop and legal deletion differ; all-train cessation, reopening, maintenance, track removal and geometry not inferred.",
                      "Worksheet year-cell counts are not event counts; first rows for schema interpretation only.",
                      "No event-window/support or ecology estimates; US calendar stop unchanged."]}
        a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(result,indent=2,ensure_ascii=False,allow_nan=False));print(json.dumps(result,ensure_ascii=False,allow_nan=False),flush=True)
