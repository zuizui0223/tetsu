#!/usr/bin/env python3
"""Public independent butterfly source intake, not an ecological effect fit."""
import collections,csv,hashlib,io,json,math,re,subprocess,urllib.request,urllib.error,zipfile
from pathlib import Path

BASE=Path("source/independent_butterfly")
OUT=Path("results/independent_butterfly_intake.json")
IDS={"locations":"d7256b49-f2e3-4ae7-907d-af729610c768","indices":"53a1c705-4437-48bb-9bcd-b68977f8edd9"}
CAP=250_000_000

def get(url,p,cap=CAP):
    req=urllib.request.Request(url,headers={"User-Agent":"tetsu-independent-butterfly-source-intake/1.0","Accept":"*/*"})
    try:
        with urllib.request.urlopen(req,timeout=90) as r:
            h=hashlib.sha256();n=0
            with p.open("wb") as f:
                while True:
                    b=r.read(1024*1024)
                    if not b:break
                    n+=len(b)
                    if n>cap:raise ValueError("source size cap")
                    h.update(b);f.write(b)
            return {"status":"downloaded","url":url,"bytes":n,"sha256":h.hexdigest(),"etag":r.headers.get("ETag"),"last_modified":r.headers.get("Last-Modified")}
    except urllib.error.HTTPError as e:return {"status":"http_"+str(e.code),"url":url}
    except (urllib.error.URLError,TimeoutError,ValueError) as e:return {"status":type(e).__name__,"url":url}
def norm(s):return re.sub(r"[^a-z0-9]","",s.lower())
def detect_encoding(z,n):
    import codecs
    for enc in ("utf-8-sig","cp1252"):
        dec=codecs.getincrementaldecoder(enc)(errors="strict")
        try:
            with z.open(n) as f:
                while True:
                    b=f.read(1024*1024)
                    if not b:break
                    dec.decode(b)
            dec.decode(b"",final=True)
            return enc
        except UnicodeDecodeError:
            continue
    raise UnicodeError("CSV is neither strict UTF-8 nor Windows-1252")

def csv_audit(z,n):
    with z.open(n) as f:
        sample=f.read(65536)
    enc=detect_encoding(z,n)
    txt=sample.decode(enc,errors='ignore')
    try:dia=csv.Sniffer().sniff(txt,delimiters=",;\t")
    except csv.Error:dia=csv.excel
    with z.open(n) as f:
        r=csv.DictReader(io.TextIOWrapper(f,encoding=enc,newline=""),dialect=dia)
        cols=r.fieldnames or [];counts=collections.Counter();numeric={k:[0,None,None] for k in cols}
        selected={k:set() for k in cols if any(x in norm(k) for x in ("site","species","year","surveytype","transecttype"))}
        bounded={k:True for k in selected}
        rows=0;bad=0
        for q in r:
            rows+=1
            if None in q or any(v is None for v in q.values()):bad+=1;continue
            for k,v in q.items():
                v=v.strip()
                if v.lower() in ("","na","nan","null"):continue
                counts[k]+=1
                try:x=float(v)
                except ValueError:x=None
                if x is not None and math.isfinite(x):
                    a=numeric[k];a[0]+=1;a[1]=x if a[1] is None else min(a[1],x);a[2]=x if a[2] is None else max(a[2],x)
                if k in selected and bounded[k]:
                    selected[k].add(v)
                    if len(selected[k])>50000:bounded[k]=False;selected[k].clear()
    return {"member":n,"encoding":enc,"rows":rows,"malformed":bad,"columns":cols,"nonmissing":dict(counts),
            "numeric_ranges":{k:{"n":v[0],"min":v[1],"max":v[2]} for k,v in numeric.items() if v[0]},
            "distinct_candidate_keys":{k:len(v) if bounded[k] else ">50000" for k,v in selected.items()}}
def archive(p):
    if not zipfile.is_zipfile(p):return {"status":"not_zip"}
    with zipfile.ZipFile(p) as z:
        info=z.infolist();total=sum(v.file_size for v in info)
        if total>1_500_000_000:raise ValueError("uncompressed cap")
        members=[{"name":x.filename,"bytes":x.file_size} for x in info if not x.is_dir()]
        tables=[csv_audit(z,n.filename) for n in info if n.filename.lower().endswith(".csv")]
        # Documentation text only, not individual records. Only named codebooks/readme files.
        docs=[]
        for n in info:
            low=n.filename.lower()
            if low.endswith((".txt",".md")) and ("readme" in low or "metadata" in low or "description" in low or "documentation" in low) and n.file_size<100000:
                t=z.read(n).decode("utf-8",errors="replace")
                docs.append({"name":n.filename,"text":t[:12000]})
        return {"status":"zip_verified","members":members,"csv":tables,"documentation":docs}
def main():
    BASE.mkdir(parents=True,exist_ok=True);OUT.parent.mkdir(parents=True,exist_ok=True)
    result={"version":"independent-butterfly-intake-v1","ukbms":{}}
    for label,uid in IDS.items():
        # Publisher catalogue linked directly to the original open data package.
        result["ukbms"][label]={}
        for kind,url in (("data","https://catalogue.ceh.ac.uk/download/"+uid+"?url=https%3A%2F%2Fdata-package.ceh.ac.uk%2Fdata%2F"+uid),("docs","https://data-package.ceh.ac.uk/sd/"+uid+".zip")):
            p=BASE/(label+"_"+kind+".zip")
            v=get(url,p)
            if v["status"]=="downloaded":
                try:v["archive"]=archive(p)
                except Exception as e:v["archive"]={"status":"schema_error","error_type":type(e).__name__}
            result["ukbms"][label][kind]=v
        print(json.dumps({"ukbms_"+label:result["ukbms"][label]},allow_nan=False),flush=True)
    p=BASE/"moron_table_s1.doc"
    u="https://journals.plos.org/plosone/article/file?id=10.1371%2Fjournal.pone.0101297.s003&type=supplementary"
    v=get(u,p,20_000_000)
    if v["status"]=="downloaded":
        magic=p.read_bytes()[:8]
        if magic==bytes.fromhex("d0cf11e0a1b11ae1"):
            q=subprocess.run(["antiword","-w","0",str(p)],capture_output=True,text=True,timeout=45)
            v["parse"]={"returncode":q.returncode,"lines":len(q.stdout.splitlines()),"characters":len(q.stdout)}
            if q.returncode==0:
                # Print only schema/header lines and limited first records to establish parser shape.
                lines=q.stdout.splitlines()
                v["parse"]["header_preview"]=[s[:240] for s in lines[:14]]
                v["parse"]["butterfly_header_lines"]=[s[:240] for s in lines if re.search(r"butterfl|occurrence|abundance|grassland|embankment",s,re.I)][:22]
                (BASE/"moron_table_s1_extracted.txt").write_text(q.stdout)
        elif zipfile.is_zipfile(p):
            with zipfile.ZipFile(p) as z:v["parse"]={"kind":"zip_document","members":z.namelist()}
        else:v["parse"]={"kind":"unrecognized_format"}
    result["poland"]=v
    result["limits"]="Source and schema intake only; no ecological estimates, no sensitive site reconstruction, no raw sites or monitoring records exported. UKBMS attribution required. Site point is not presumed a measured trackside transect."
    OUT.write_text(json.dumps(result,allow_nan=False))
    print(json.dumps({"poland":v},allow_nan=False),flush=True)
if __name__=="__main__":main()
