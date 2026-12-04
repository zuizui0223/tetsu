"""Build survey-first Australian and Taiwanese point-visit inputs from publisher archives."""
import argparse
import csv
import json
import re
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from zipfile import ZipFile

import pandas as pd
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

AU_MAP="https://services-ap1.arcgis.com/ypkPEy1AmwPKGNNv/arcgis/rest/services/Railway_Lines_vw/FeatureServer/0"


def aus_map(cache):
    folder=cache/"rail_pages";folder.mkdir(exist_ok=True)
    def get(q):
        s=requests.Session()
        s.mount("https://",HTTPAdapter(max_retries=Retry(total=5,backoff_factor=1,status_forcelist=(429,500,502,503,504))))
        r=s.get(AU_MAP+"/query",params=q,timeout=90);r.raise_for_status()
        d=r.json()
        if "error" in d: raise ValueError(d["error"])
        return d
    idfile=folder/"ids.json"
    if not idfile.exists():
        d=get(dict(f="json",where="featuresubtype=90015",geometry="111,-45,155,-29.8",
                   inSR=4326,geometryType="esriGeometryEnvelope",returnIdsOnly="true"))
        idfile.write_text(json.dumps(sorted(d["objectIds"])))
    ids=json.loads(idfile.read_bytes())
    def page(pos):
        part=ids[pos:pos+150];f=folder/f"{pos:05d}.json"
        if not f.exists():
            d=get(dict(f="geojson",objectIds=",".join(map(str,part)),outSR=4326,returnGeometry="true",
                 outFields="objectid,name,operational_status,ground_relationship,feature_date,attribute_date,source_ufi"))
            if sorted(r["properties"]["objectid"] for r in d["features"])!=part:raise ValueError("Missing rail features")
            f.write_text(json.dumps(d["features"],separators=(",",":")),encoding="utf8")
    with ThreadPoolExecutor(6) as pool:list(pool.map(page,range(0,len(ids),150)))
    print("Australian map features",len(ids),flush=True)


def australia(cache):
    # Stream only relevant records; reading to EOF also checks the source ZIP CRC.
    data={}; conflicting=set(); withheld=set(); filtered=Counter()
    dates=[f'"{y}-'.encode() for y in range(2020,2025)]
    with ZipFile(cache/"birdata.zip") as z,z.open("occurrence.tsv") as f:
        meta=ET.fromstring(z.read("meta.xml")).find("{*}core")
        idx={v.attrib["term"].split("/")[-1]:int(v.attrib["index"]) for v in meta if "term" in v.attrib}
        for line in f:
            if b'20 minute' not in line.lower() and b'5 minute point' not in line.lower():continue
            if not any(s in line for s in dates):continue
            # Darwin Core fields are quoted TSV. The provider escapes internal tabs.
            r=next(csv.reader([line.decode("utf8")],delimiter="\t"))
            def value(k):return r[idx[k]].strip()
            protocol=value("samplingProtocol").lower()
            if protocol not in ("2ha, 20 minute search","5 minute point search","20 minute fixed point count","20 minute fixed-point count",
                                 "20 minute fixed site count","20 minute fixed point survey"):continue
            date=value("eventDate")[:10]
            if not re.fullmatch(r"202[0-4]-\d\d-\d\d",date) or not "09-01"<=date[5:]<="10-08":continue
            ev=value("eventID")
            if value("dataGeneralizations") or value("informationWithheld"):
                withheld.add(ev)
                continue
            if not value("decimalLatitude") or not value("decimalLongitude"):continue
            y,x=float(value("decimalLatitude")),float(value("decimalLongitude"))
            if not (-45<=y<=-30 and 111<=x<=155):continue
            err=value("coordinateUncertaintyInMeters")
            if err and float(err)>100:continue
            obs=value("recordedBy");ev=value("eventID")
            if not ev:continue
            filtered[protocol]+=1
            key=(x,y,date,obs,protocol,value("recordedByID"),value("samplingEffort"))
            if ev not in data:data[ev]=(key,set())
            if key!=data[ev][0]:conflicting.add(ev)
            if value("occurrenceStatus").upper() in ("PRESENT","DETECTED"):
                bird=re.match(r"^([A-Z][a-z-]+ [a-z-]+)(?:\s|$)",re.sub(r"\s+\([A-Z][a-z-]+\)(?=\s)", "",value("scientificName")))
                if bird and value("class")=="Aves":data[ev][1].add(bird[1])
    rows=[]
    for ev,((x,y,date,obs,protocol,recorder_id,effort),birds) in data.items():
        if ev in conflicting:continue
        rows.append(dict(eventID=ev,lon=x,lat=y,date=date,year=int(date[:4]),observer=obs,recorder_id=recorder_id,effort=effort,complete=ev not in withheld,protocol=protocol,species=sorted(birds)))
    pd.DataFrame(rows).to_pickle(cache/"au_events.pkl")
    print("Australia",len(rows),"visits",len(conflicting),"conflicting identifiers",filtered,flush=True)


def taiwan(cache):
    with ZipFile(cache/"taiwan.zip") as z:
        cols=["eventID","locationID","eventDate","decimalLongitude","decimalLatitude","samplingEffort","coordinateUncertaintyInMeters"]
        events=pd.read_csv(z.open("event.txt"),sep="\t",usecols=cols,low_memory=False)
        ev=events[events.eventID.str.match(r"^TWBBS_202[0-2]_[^_]+_\d+_\d+$",na=False)&
                 events.eventDate.str[5:7].isin(["03","04","05","06"])&events.samplingEffort.eq("6 observer-minutes")&
                 events.coordinateUncertaintyInMeters.le(100)].copy()
        ev["year"]=ev.eventDate.str[:4].astype(int);ev["visit"]=ev.eventID.str.split("_").str[-1]
        ev["site"]=ev.eventID.str.rsplit("_",n=2).str[0]
        ev["day"]=pd.to_datetime(ev.eventDate)
        # Require an actual, later second visit to the same point, not just a planned first visit.
        second=ev[ev.visit.eq("02")].groupby(["year","locationID"]).day.min().rename("second")
        ev=ev[ev.visit.eq("01")].join(second,on=["year","locationID"])
        ev=ev[ev.day.lt(ev.second)].copy()
        if ev.eventID.duplicated().any():raise ValueError("Duplicate point visit")
        ids=set(ev.eventID)
        obs=pd.read_csv(z.open("occurrence.txt"),sep="\t",usecols=["occurrenceID","eventID","scientificName","recordedBy","individualCount"],low_memory=False)
        obs=obs[obs.eventID.isin(ids)].copy()
        occ_ids=set(obs.occurrenceID);period={};distance={};teams=defaultdict(set)
        for m in pd.read_csv(z.open("measurementorfacts.txt"),sep="\t",usecols=["id","measurementType","measurementValue","measurementDeterminedBy"],
                             chunksize=200000,low_memory=False):
            inside=m[m.id.isin(occ_ids)]
            for col,store in (("時段",period),("距離",distance)):
                a=inside[inside.measurementType.eq(col)]
                store.update(zip(a.id,a.measurementValue))
            for r in m[m.id.isin(ids)&m.measurementDeterminedBy.notna()].itertuples():
                teams[r.id].add(r.measurementDeterminedBy.strip())
        period_values=Counter(str(v) for v in period.values());distance_values=Counter(str(v) for v in distance.values())
        def flags(v):
            return str(v).lower().replace(" ","").replace("–","-")
        times=obs.occurrenceID.map(period).map(flags);radii=obs.occurrenceID.map(distance).map(flags)
        standard=times.isin(["0-3minutes","3-6minutes","0-6minutes"])
        bands=radii.str.extract(r"^(\d+)-(\d+)m$").apply(pd.to_numeric,errors="coerce")
        inside=bands[0].ge(0)&bands[1].le(100)&bands[1].ge(bands[0])
        outside=radii.isin([">100m","flyover"]) | times.eq("supplementary")
        detected=pd.to_numeric(obs.individualCount,errors="coerce").gt(0)
        unknown=set(obs.loc[detected&~outside&~(standard&inside),"eventID"])
        in_time=obs[standard&inside&detected].copy()
        in_time["sp"]=in_time.scientificName.str.extract(r"^([A-Z][a-z-]+ [a-z-]+)",expand=False)
        lists=in_time.groupby("eventID").sp.agg(lambda s:sorted(set(s.dropna()))).to_dict()
        recorders=obs.groupby("eventID").recordedBy.agg(lambda a:set(a.dropna())).to_dict()
        def team(x):
            labels=teams.get(x,set())|recorders.get(x,set())
            norm={tuple(sorted(s.strip() for s in re.split("[、,，;；]",v) if s.strip())) for v in labels}
            return "|".join(next(iter(norm))) if len(norm)==1 else ""
        ev["observer"]=ev.eventID.map(team);ev["species"]=[lists.get(i,[]) for i in ev.eventID]
        ev["complete"]=~ev.eventID.isin(unknown)
        ev["protocol"]="6min point";ev=ev.rename(columns={"eventDate":"date","decimalLongitude":"lon","decimalLatitude":"lat"})
        ev.to_pickle(cache/"tw_events.pkl")
        print("Taiwan",len(ev),"paired first visits; events with team",ev.observer.ne("").sum(),
              "time",period_values,"radius",distance_values,flush=True)


def nps(cache):
    d=pd.read_csv(cache/"nps.csv",low_memory=False)
    d=d[d.EventYear.between(2020,2024)&d.ExcludeEvent.eq(0)&d.IsPointCUI.eq(0)&
        d.XYAccuracy.eq(">=5m and <14m")&d.Datum.eq("NAD83")].copy()
    events=d.drop_duplicates("EventID").copy()
    later=events[events.VisitNumber.ge(2)].groupby(["PointCode","EventYear"]).EventDate.min().rename("later")
    e=events[events.VisitNumber.eq(1)&events.EventDate.str[5:].between("05-15","06-15")].join(later,on=["PointCode","EventYear"])
    e=e[e.EventDate.lt(e.later.fillna(""))&e.ObserverID.notna()].copy()
    eligible=d[d.EventID.isin(e.EventID)&d.ExcludeObservation.eq(0)&d.Incidental.eq(0)&d.Juvenile.eq(0)]
    positive=eligible[eligible.FirstFiveMinutes.eq(1) & eligible.FirstObservation.eq(1)]
    unknown=set(positive.loc[~positive.Distance.isin(["0-50","> 50"]),"EventID"])
    visits=positive[positive.Distance.eq("0-50")].copy()
    visits["sp"]=visits.ScientificName.str.extract(r"^([A-Z][a-z-]+ [a-z-]+)",expand=False)
    lists=visits.groupby("EventID").sp.agg(lambda x:sorted(set(x.dropna()))).to_dict()
    e["species"]=[lists.get(i,[]) for i in e.EventID]
    e["complete"]=~e.EventID.isin(unknown)
    # Pennsylvania and Virginia have the most revisited first-round stations in this archive.
    e=e[e.UnitCode.isin(["VAFO","HOFU","GETT","BOWA","COLO","FRSP","RICH","PETE"])].copy()
    e["observer"]=e.ObserverID.astype(str);e["eventID"]="NPS-"+e.EventID.astype(str)
    e["protocol"]="5min first half of 10min point, 50m"
    e=e.rename(columns={"EventDate":"date","EventYear":"year","Longitude":"lon","Latitude":"lat"})
    e[["eventID","UnitCode","PointCode","lon","lat","date","year","observer","protocol","species","complete"]].to_pickle(cache/"us_events.pkl")
    print("NPS observed first-round revisits",len(e),"fully distance-coded",int(e.complete.sum()),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("source",choices=["australia","taiwan","aus_map","nps"])
    p.add_argument("cache",type=Path);a=p.parse_args();globals()[a.source](a.cache)
