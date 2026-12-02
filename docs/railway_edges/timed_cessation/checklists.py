"""Read public eBird/GBIF checklist detections in the four Hokkaido cells."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry
from observations import AVONET, REGIONS, YEARS, TF, SALT

URL = "https://api.gbif.org/v1/occurrence/search"
DATASET = "4fa7b334-ce0d-4e88-aaae-2e0c138d049e"


def collect(job, cache, low, candidates=None, day=None, month=None):
    (x,y), year = job
    dest = cache / (f"{x}_{y}_{year}" + (f"_{month}" if month else "") + ".json.gz")
    if dest.exists():
        return
    s = requests.Session()
    s.mount("https://",HTTPAdapter(max_retries=Retry(total=5,backoff_factor=2,status_forcelist=[429,500,502,503,504])))
    w,b = TF.transform(x*200000-17400000,y*200000-7400000)
    e,n = TF.transform((x+1)*200000-17400000,(y+1)*200000-7400000)
    p = dict(datasetKey=DATASET,decimalLatitude=f"{b},{n}",decimalLongitude=f"{w},{e}",year=year,limit=300)
    ids=set()
    records={}
    counts=Counter()
    if day:
        p["day"]=day
    if month:
        p["month"]=month
    chunks=[None]
    if candidates is not None:
        d=s.get(URL,params=dict(p,limit=0,facet="speciesKey",facetLimit=1500),timeout=90)
        d.raise_for_status()
        d=d.json()
        facet=d["facets"][0]["counts"]
        assert len(facet)<1500
        keys=sorted(int(v["name"]) for v in facet if int(v["name"]) in candidates)
        chunks=[keys[i:i+45] for i in range(0,len(keys),45)]
    total=0
    for chunk in chunks:
      start=0
      if chunk:
        p["speciesKey"]=chunk
      while True:
        r=s.get(URL,params=dict(p,offset=start),timeout=90)
        r.raise_for_status()
        d=r.json()
        if start==0:
            expected=d["count"]
            assert expected<100000
        for v in d["results"]:
            assert v["key"] not in ids and v["datasetKey"]==DATASET
            ids.add(v["key"])
            lat,lon=v["decimalLatitude"],v["decimalLongitude"]
            if not (w<=lon<e and b<=lat<n) or v.get("occurrenceStatus") not in ("PRESENT","DETECTED"):
                continue
            sp=(v.get("species") or "").lower()
            if sp not in low:
                continue
            counts["low"]+=1
            date=(v.get("eventDate") or "")[:10]
            observer=v.get("recordedBy")
            event=v.get("eventID")
            site=v.get("locality") or ""
            if not (observer and observer.startswith("obsr") and event and len(date)==10 and date.startswith(str(year))):
                continue
            # Keep all distinct species on a checklist, including archive rows identified below species.
            obs=hashlib.blake2b(observer.encode(),key=SALT,digest_size=8).hexdigest()
            records[(event,sp)]=(sp,obs,date,event,site)
        start+=len(d["results"])
        if d["endOfRecords"]:
            break
        assert len(d["results"])>0
      assert expected==start
      total+=start
    assert total==len(ids)
    tmp=dest.with_suffix(".tmp")
    with gzip.open(tmp,"wt",encoding="utf8") as f:
        json.dump(dict(fetched=total,counts=counts,records=list(records.values())),f)
    tmp.replace(dest)
    print(dest.name,total,len(records),flush=True)


def backbone(cache,low):
    path=cache/"regional_low_keys.json"
    if not path.exists():
        observed=set()
        for name,pp in REGIONS.items():
            if not name.startswith("ES"):
                continue
            for x,y in pp:
                w,b=TF.transform(x*200000-17400000,y*200000-7400000)
                e,n=TF.transform((x+1)*200000-17400000,(y+1)*200000-7400000)
                p=dict(datasetKey=DATASET,year="2019,2025",day=15,decimalLatitude=f"{b},{n}",
                       decimalLongitude=f"{w},{e}",limit=0,facet="speciesKey",facetLimit=2000)
                rr=requests.get(URL,params=p,timeout=60)
                rr.raise_for_status()
                facet=rr.json()["facets"][0]["counts"]
                assert len(facet)<2000
                observed.update(int(v["name"]) for v in facet)
        folder=cache/"taxonomy"
        folder.mkdir(exist_ok=True)
        def name_for(key):
            receipt=folder/(str(key)+".txt")
            if receipt.exists():
                return key,receipt.read_text(encoding="utf8")
            r=requests.get("https://api.gbif.org/v1/species/"+str(key),timeout=45)
            r.raise_for_status()
            d=r.json()
            assert d["key"]==key
            name=d.get("canonicalName","").lower()
            receipt.write_text(name,encoding="utf8")
            return key,name
        with ThreadPoolExecutor(6) as ex:
            keys=[k for k,n in ex.map(name_for,sorted(observed)) if n in low]
        path.write_text(json.dumps(sorted(keys)))
        print("regional inventory",len(observed),"low HWI",len(keys),flush=True)
    return set(json.loads(path.read_bytes()))


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--cache",required=True,type=Path)
    ap.add_argument("--country",choices=("ES","JP","SK"),default="JP")
    ap.add_argument("--monthly",action="store_true")
    ap.add_argument("--event-year",action="store_true")
    args=ap.parse_args()
    args.cache.mkdir(exist_ok=True,parents=True)
    data=requests.get(AVONET,timeout=45).content
    assert hashlib.sha256(data).hexdigest()=="a8f0e0c889a05485f306029433cd45068836324e2bc6cf5b1ed8e34417f3d5fe"
    low=set()
    for r in csv.DictReader(io.StringIO(data.decode("utf-8-sig"))):
        try:
            if 0<=float(r["Hand-Wing.Index"])<21:
                low.add(r["Species1"].strip().lower())
        except ValueError:
            pass
    keys=backbone(args.cache,low) if args.country=="ES" else None
    day=15 if args.country=="ES" else None
    jobs=[(c,y) for k,v in REGIONS.items() if k.startswith(args.country) for c in v
          for years in YEARS[args.country] for y in years]
    if args.event_year:
        jobs=[(c,YEARS[args.country][0][-1]+1) for k,v in REGIONS.items() if k.startswith(args.country) for c in v]
    if args.monthly:
        jobs=[j for j in jobs if not (args.cache/("%s_%s_%s.json.gz"%(*j[0],j[1]))).exists()]
        monthly=args.cache/"months"
        monthly.mkdir(exist_ok=True)
        with ThreadPoolExecutor(6) as ex:
            list(ex.map(lambda q:collect(q[0],monthly,low,keys,day,q[1]),[(j,m) for j in jobs for m in range(1,13)]))
        for cell,year in jobs:
            prefix="%s_%s_%s"%(*cell,year)
            pieces=[]
            for m in range(1,13):
                with gzip.open(monthly/(prefix+f"_{m}.json.gz"),"rt") as f:
                    pieces.append(json.load(f))
            rec=[r for p in pieces for r in p["records"]]
            assert len(rec)==len({(r[0],r[3]) for r in rec})
            merged=dict(fetched=sum(p["fetched"] for p in pieces),records=rec,
                        counts=dict(low=sum(p["counts"].get("low",0) for p in pieces)))
            dest=args.cache/(prefix+".json.gz")
            if not dest.exists():
                tmp=dest.with_suffix(".monthlytmp")
                with gzip.open(tmp,"wt") as f:
                    json.dump(merged,f)
                tmp.replace(dest)
    else:
        with ThreadPoolExecutor(5) as ex:
            list(ex.map(lambda j:collect(j,args.cache,low,keys,day),jobs))
