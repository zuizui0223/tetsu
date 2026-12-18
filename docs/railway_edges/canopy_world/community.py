"""Rebuild checklist detections and photographic occurrences for matched 200-km cells."""
import argparse,csv,gzip,hashlib,io,json,sys,time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry
from routes import CACHE,HERE
sys.path.insert(0,str(HERE.parent/"timed_cessation"))
from observations import AVONET,SALT,TF
from checklists import collect
from compare import divide,halves_score,traits

INAT="50c9509d-22c7-4a22-a47d-8c48425ef4a7"
# Six butterfly families present in the five countries. Hedylidae are Neotropical.
TAXA={"plants":[7707728],"butterflies":[6953,1933999,5473,9417,7017,5481]}
def session():
    s=requests.Session()
    s.mount("https://",HTTPAdapter(max_retries=Retry(total=5,backoff_factor=1,status_forcelist=[429,500,502,503,504])))
    return s

def low_names():
    path=CACHE/"avonet.csv"
    if not path.exists():
        r=session().get(AVONET,timeout=60);r.raise_for_status();path.write_bytes(r.content)
    assert hashlib.sha256(path.read_bytes()).hexdigest()=="a8f0e0c889a05485f306029433cd45068836324e2bc6cf5b1ed8e34417f3d5fe"
    out=set()
    for row in csv.DictReader(io.StringIO(path.read_text(encoding="utf-8-sig"))):
        try:
            if 0<=float(row["Hand-Wing.Index"])<21:out.add(row["Species1"].lower().strip())
        except ValueError:pass
    return out

def photo(cell,year,group,folder,day):
    x,y=cell
    dest=folder/f"{x}_{y}_{year}.json.gz"
    if dest.exists():return
    lo,bot=TF.transform(x*200000-17400000,y*200000-7400000)
    hi,top=TF.transform((x+1)*200000-17400000,(y+1)*200000-7400000)
    params=dict(datasetKey=INAT,taxonKey=TAXA[group],year=year,decimalLatitude=f"{bot},{top}",
                decimalLongitude=f"{lo},{hi}",occurrenceStatus="PRESENT",hasCoordinate="true",limit=300)
    if day:params["day"]=day
    s=session();ids=set();recs=[];offset=0
    while True:
        r=s.get("https://api.gbif.org/v1/occurrence/search",params=dict(params,offset=offset),timeout=75);r.raise_for_status();d=r.json()
        if offset==0:
            expected=d["count"]; assert expected<100000,(cell,year,group,expected)
        for v in d["results"]:
            assert v["datasetKey"]==INAT and v["key"] not in ids
            ids.add(v["key"]);name=v.get("species","");date=(v.get("eventDate") or "")[:10];acc=v.get("coordinateUncertaintyInMeters");observer=v.get("recordedBy")
            if not(name and observer and len(date)==10 and acc is not None and 0<=acc<=1000 and
                   lo<=v["decimalLongitude"]<hi and bot<=v["decimalLatitude"]<top):continue
            assert int(date[:4])==year and (not day or int(date[-2:])==day)
            hashed=hashlib.blake2b(observer.encode(),key=SALT,digest_size=8).hexdigest()
            recs.append([name.lower(),hashed,date,v["key"]])
        offset+=len(d["results"])
        if d["endOfRecords"]:break
        assert d["results"]
    assert len(ids)==expected==offset
    tmp=dest.with_suffix(".tmp")
    with gzip.open(tmp,"wt",encoding="utf8") as f:json.dump(dict(fetched=expected,records=recs),f)
    tmp.replace(dest)
    print(group,cell,year,expected,len(recs),flush=True)

def path_for(group):
    return CACHE/("gbif_"+group+("_all" if group=="butterflies" else "_15"))

def acquire(cells,years,groups):
    low=low_names()
    def job(t):
        c,y,g=t;folder=path_for(g);folder.mkdir(exist_ok=True)
        if g=="birds":collect((c,y),folder,low,day=15)
        else:photo(c,y,g,folder,None if g=="butterflies" else 15)
    with ThreadPoolExecutor(5) as pool:
        list(pool.map(job,[(c,y,g) for g in groups for y in years for c in cells]))

if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("--cells",nargs="+",required=True);ap.add_argument("--years",type=int,nargs="+",required=True)
    ap.add_argument("--groups",nargs="+",default=["birds","plants","butterflies"]);a=ap.parse_args()
    acquire(sorted({tuple(map(int,c.split(","))) for c in a.cells}),a.years,a.groups)
