#!/usr/bin/env python3
"""Follow publisher's public DOWNLOAD links; read source documentation and schema."""
import collections,csv,hashlib,io,json,re,zipfile,xml.etree.ElementTree as ET
from pathlib import Path
import audit_independent_butterfly_intake as prior
NS={"w":"http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
DOC_SHA={"locations":"7986c112fb1868a5fcefb8525abbcd2bc15bca6a2b72b0de590020f975c97a09","indices":"b30ee59d8bdab52084f916e899f9432ae096e1e14738dba4372d752a3aefba5d"}
def docs(p,label):
    current=hashlib.sha256(p.read_bytes()).hexdigest()
    expected={"locations":("supporting-documents/ukbms_site_data_2024.docx",25506),"indices":("supporting-documents/ukbms_site_indices_2024.docx",28726)}[label]
    out=[]
    with zipfile.ZipFile(p) as z:
        for n in z.namelist():
            if not n.lower().endswith(".docx"):continue
            if (n,z.getinfo(n).file_size)!=expected:raise ValueError("documentation member identity/size changed")
            raw=z.read(n)
            with zipfile.ZipFile(io.BytesIO(raw)) as d:
                root=ET.fromstring(d.read("word/document.xml"))
            pars=["".join(t.text or "" for t in p.findall(".//w:t",NS)) for p in root.findall(".//w:p",NS)]
            out.append({"name":n,"member_sha256":hashlib.sha256(raw).hexdigest(),"paragraphs":[s for s in pars if s.strip()][:180]})
    if len(out)!=1:raise ValueError('missing expected document')
    return {'previous_zip_sha256':DOC_SHA[label],'current_zip_sha256':current,'zip_exact_replay':current==DOC_SHA[label],'documents':out,'limits':'A ZIP may be repackaged. Member name and length checked; previous member hash unavailable. Do not claim exact content replay.'}
def inspect_ids(p):
    out={}
    with zipfile.ZipFile(p) as z:
        for n in z.namelist():
            if not n.lower().endswith(".csv"):continue
            with z.open(n) as f:
                sample=f.read(65536)
            enc=prior.detect_encoding(z,n)
            t=sample.decode(enc,errors="ignore")
            try:dia=csv.Sniffer().sniff(t,delimiters=",;\t")
            except csv.Error:dia=csv.excel
            with z.open(n) as f:
                rows=csv.DictReader(io.TextIOWrapper(f,encoding=enc,newline=""),dialect=dia)
                cols=rows.fieldnames or []
                # Only explicit identifier column names. Never treat site name as ID.
                ids=[c for c in cols if prior.norm(c) in ("siteid","sitecode","sitenumber","site","ukbmssiteid","ukbmssitecode")]
                if len(ids)!=1:continue
                c=ids[0];all_ids=set();nrows=0;missing=0
                for rr in rows:
                    nrows+=1;v=(rr.get(c) or "").strip()
                    if v:all_ids.add(v)
                    else:missing+=1
                out[n]={"column":c,"ids":all_ids,"rows":nrows,"missing":missing}
    return out
def main():
    base=Path("source/ukbms");base.mkdir(parents=True,exist_ok=True)
    out={"version":"ukbms-2024-direct-intake-v1","sources":{},"attribution":"Contains UK Butterfly Monitoring Scheme (UKBMS) data © copyright and database right Butterfly Conservation, the UK Centre for Ecology & Hydrology, British Trust for Ornithology, and the Joint Nature Conservation Committee."}
    ident={}
    for label,uid in prior.IDS.items():
        q={}
        p=base/(label+"_data.zip")
        # These .zip URLs were followed from the public EIDC download pages.
        q["data"]=prior.get("https://data-package.ceh.ac.uk/data/"+uid+".zip",p)
        if q["data"]["status"]=="downloaded":
            q["data"]["archive"]=prior.archive(p)
            if q["data"]["archive"]["status"]=="zip_verified":
                ident[label]=inspect_ids(p)
                q["site_key_audit"]={k:{**{a:b for a,b in v.items() if a!="ids"},"unique_ids":len(v["ids"])} for k,v in ident[label].items()}
        p=base/(label+"_docs.zip")
        q["docs"]=prior.get("https://data-package.ceh.ac.uk/sd/"+uid+".zip",p)
        if q["docs"]["status"]=="downloaded":
            try:q["documentation"]=docs(p,label)
            except Exception as e:q["documentation"]={"status":"unverified","reason":type(e).__name__}
        out["sources"][label]=q
        print(json.dumps({label:q},allow_nan=False),flush=True)
    if set(ident)==set(prior.IDS):
        out["site_id_overlap"]=[{"location_table":a,"index_table":b,"location_key":x["column"],"index_key":y["column"],"location_ids":len(x["ids"]),"index_ids":len(y["ids"]),"shared_ids":len(x["ids"]&y["ids"]),"index_ids_without_public_location":len(y["ids"]-x["ids"])} for a,x in ident["locations"].items() for b,y in ident["indices"].items()]
    print(json.dumps({"site_id_overlap":out.get("site_id_overlap")},allow_nan=False),flush=True)
    p=Path("results/ukbms_direct_intake.json");p.parent.mkdir(parents=True,exist_ok=True);p.write_text(json.dumps(out,allow_nan=False))
if __name__=="__main__":main()
