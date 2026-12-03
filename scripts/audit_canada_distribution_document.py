#!/usr/bin/env python3
"""Inspect original publisher distribution documentation. No source redistribution."""
import argparse,hashlib,json,os,pathlib,re,subprocess,tempfile,urllib.parse
from audit_denmark_canada_rail_history import CANADA,PID,fetch
def main():
    p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args()
    u=CANADA+'/api/datasets/:persistentId/versions/2.0?'+urllib.parse.urlencode({'persistentId':PID})
    raw,rc=fetch(u,4_000_000);j=json.loads(raw);v=j.get('data',{})
    if j.get('status')!='OK' or v.get('versionNumber')!=2 or v.get('versionMinorNumber')!=0:raise ValueError('Wrong version')
    files=[f for f in v['files'] if f['dataFile']['filename']=='Historical Railways Distribution Info.doc']
    if len(files)!=1:raise ValueError('Unexpected documentation inventory')
    f=files[0];d=f['dataFile']
    if f.get('restricted') or d.get('restricted'):raise ValueError('Restricted documentation')
    b,receipt=fetch(CANADA+'/api/access/datafile/'+str(d['id']),1_000_000)
    chk=d.get('checksum',{});alg=chk.get('type','').lower().replace('-','')
    if alg not in ('md5','sha1','sha256','sha512') or hashlib.new(alg,b).hexdigest().lower()!=chk.get('value','').lower():raise ValueError('Publisher checksum mismatch')
    if len(b)!=d['filesize']:raise ValueError('Publisher size mismatch')
    with tempfile.TemporaryDirectory() as tmp:
        path=pathlib.Path(tmp)/'original.doc';path.write_bytes(b)
        txt=subprocess.check_output(['antiword',str(path)],timeout=30).decode('utf-8',errors='replace')
    # Preserve only short, relevant snippets and schema evidence, not raw text.
    lines=txt.splitlines();hit=[]
    for i,l in enumerate(lines):
        if re.search(r'ABNDND|CNSTRCTD|abandon|last train|cessation|reopen|closed|closure|license|licence|copyright|distribut|permission|proprietary|commercial|ESRI',l,re.I):
            hit.append({'line':i+1,'snippet':' '.join(lines[max(0,i-1):i+2]).strip()[:320]})
    out={'version':'canada-original-distribution-document-v1','metadata_receipt':rc,'receipt':receipt,'publisher_checksum':chk,'source_line_count':len(lines),'matched_snippets':hit[:60],'limits':['Snippets only from original public document; no source file redistributed. Date definition requires interpretation; not last-train evidence.']}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,ensure_ascii=False));print(json.dumps(out,ensure_ascii=False),flush=True)
if __name__=='__main__':main()
