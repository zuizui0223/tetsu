"""Download the same three eBird dates per month in all NZ cells; checkpoint each response."""
import gzip,hashlib,json,time
import requests
from concurrent.futures import ThreadPoolExecutor
from community import CACHE,TF,SALT,low_names,session
from checklists import URL,DATASET

def obtain_keys(keyfile,cells,low):
    s=session();observed=set()
    for x,y in cells:
        w,b=TF.transform(x*2e5-174e5,y*2e5-74e5);e,n=TF.transform((x+1)*2e5-174e5,(y+1)*2e5-74e5)
        for yr in (2021,2022,2025):
            p=dict(datasetKey=DATASET,year=yr,decimalLatitude=f"{b},{n}",decimalLongitude=f"{w},{e}",limit=0,facet="speciesKey",facetLimit=1700)
            r=s.get(URL,params=p,timeout=80);r.raise_for_status();names=r.json()["facets"][0]["counts"];assert len(names)<1700
            observed.update(int(i["name"]) for i in names)
    def resolve(k):
        r=s.get(f"https://api.gbif.org/v1/species/{k}",timeout=60);r.raise_for_status()
        v=r.json();assert v["key"]==k
        return k,v["canonicalName"].lower()
    with ThreadPoolExecutor(3) as ex:keys=sorted(k for k,name in ex.map(resolve,sorted(observed)) if name in low)
    keyfile.parent.mkdir(exist_ok=True);keyfile.write_text(json.dumps(keys))

def run():
    keyfile=CACHE/"gbif_birds_all"/"low_species_keys_nz.json"
    low=low_names();s=requests.Session()
    areas=["NZ_stratford","NZ_otago","NZ_north"];dest=CACHE/"gbif_birds_3dates";dest.mkdir(exist_ok=True)
    pages=dest/"pages";pages.mkdir(exist_ok=True)
    cells=sorted({tuple(c) for r in areas for c in json.loads((CACHE/(r+"_esri.json")).read_bytes())["pair"]})
    if not keyfile.exists():obtain_keys(keyfile,cells,low)
    keys=json.loads(keyfile.read_bytes())
    for yr in (2022,2025,2021):
        for x,y in cells:
            output=dest/f"{x}_{y}_{yr}.json.gz"
            if output.exists():continue
            lo,b=TF.transform(x*2e5-174e5,y*2e5-74e5);hi,n=TF.transform((x+1)*2e5-174e5,(y+1)*2e5-74e5)
            params=dict(datasetKey=DATASET,year=yr,day=[5,15,25],speciesKey=keys,limit=300,
                decimalLongitude=f"{lo},{hi}",decimalLatitude=f"{b},{n}")
            offset=0;rows={};seen=set()
            while True:
                p=params|dict(offset=offset);token=hashlib.sha256(json.dumps(p,sort_keys=True).encode()).hexdigest()[:24]
                page=pages/(token+".json.gz")
                if not page.exists():
                    for attempt in range(12):
                        try:
                            resp=s.get(URL,params=p,timeout=80)
                            if resp.status_code==429 or resp.status_code>=500:
                                wait=int(resp.headers.get("Retry-After") or min(60,8*(attempt+1)))
                                time.sleep(wait);continue
                            resp.raise_for_status();raw=resp.json();break
                        except (requests.ConnectionError,requests.Timeout):
                            if attempt==11:raise
                            time.sleep(min(60,8*(attempt+1)))
                    else:raise RuntimeError(("unavailable",x,y,yr,offset))
                    records=[];ids=[]
                    for v in raw["results"]:
                        assert v["datasetKey"]==DATASET;ids.append(v["key"])
                        observer=v.get("recordedBy") or "";sp=(v.get("species") or "").lower();date=(v.get("eventDate") or "")[:10]
                        if not (observer.startswith("obsr") and sp in low and v.get("eventID") and
                             v.get("occurrenceStatus") in ("PRESENT","DETECTED") and lo<=v["decimalLongitude"]<hi and b<=v["decimalLatitude"]<n):continue
                        assert len(date)==10 and int(date[:4])==yr and int(date[-2:]) in (5,15,25)
                        obs=hashlib.blake2b(observer.encode(),key=SALT,digest_size=8).hexdigest()
                        records.append([sp,obs,date,v["eventID"]])
                    tmp=page.with_suffix(".tmp")
                    with gzip.open(tmp,"wt") as f:json.dump(dict(total=raw["count"],last=raw["endOfRecords"],ids=ids,records=records),f)
                    tmp.replace(page);time.sleep(.35)
                with gzip.open(page,"rt") as f:d=json.load(f)
                assert not seen.intersection(d["ids"]);seen.update(d["ids"])
                for r in d["records"]:rows[r[0],r[3]]=r
                offset+=len(d["ids"])
                if d["last"]:break
                assert d["ids"]
            assert len(seen)==offset==d["total"]
            temp=output.with_suffix(".tmp")
            with gzip.open(temp,"wt") as f:json.dump(dict(fetched=offset,records=list(rows.values())),f)
            temp.replace(output);print(output.name,offset,len(rows),flush=True)

if __name__=="__main__":run()
