"""Source-level visits and track geometries for the directional transfer test."""
import json
from collections import defaultdict
from pathlib import Path
from zipfile import ZipFile

import pandas as pd
from pyproj import Transformer
from shapely import STRtree
from shapely.geometry import LineString, MultiLineString, shape
from shapely.ops import linemerge, transform

from hwi_directional_sources import GRID


def project_sites(frame, epsg):
    f=frame.reset_index(drop=True).copy()
    t=Transformer.from_crs(4326,epsg,always_xy=True)
    f["x"],f["y"]=t.transform(f.lon.to_numpy(),f.lat.to_numpy())
    gx,gy=GRID.transform(f.lon.to_numpy(),f.lat.to_numpy())
    f["cell"]=list(zip(((gx+17400000)//200000).astype(int),((gy+7400000)//200000).astype(int)))
    day=pd.to_datetime(f.date).dt.dayofyear
    f["early_date"]=day
    f["late_date"]=day  # Each visit represents ONE fixed-duration count in this separate analysis.
    return f


def track_index(lines,epsg):
    proj=Transformer.from_crs(4326,epsg,always_xy=True)
    geom=[transform(proj.transform,line) for _,_,line in lines]
    return geom,[(n,s) for n,s,_ in lines],STRtree(geom)


def europe_visits(path):
    with ZipFile(path) as z:
        d=pd.read_csv(z.open("occurrence.txt"),sep="\t",low_memory=False,usecols=["eventID","eventDate",
              "decimalLongitude","decimalLatitude","coordinateUncertaintyInMeters","recordedBy","year",
              "taxonRank","scientificName","occurrenceStatus","informationWithheld","dataGeneralizations"])
    n_source=len(d)
    exact=d.eventDate.str.extract(r"^(\d{4}-\d\d-\d\d)(?:T[^/]*)?(?:/(\d{4}-\d\d-\d\d)(?:T.*)?)?$")
    d["date"]=exact[0].where(exact[1].isna() | exact[0].eq(exact[1]))
    d=d[d.year.between(2020,2025)&d.date.notna()&d.coordinateUncertaintyInMeters.between(0,100)
        &d.dataGeneralizations.isna()&d.recordedBy.notna()].copy()
    complete=~d.informationWithheld.notna().groupby(d.eventID).any()
    d=d.rename(columns={"decimalLongitude":"lon","decimalLatitude":"lat","recordedBy":"observer"})
    d["species"]=d.scientificName.str.extract(r"^([A-Z][a-z-]+ [a-z-]+)",expand=False).where(
                 d.taxonRank.str.lower().isin(["species","subspecies"])&d.occurrenceStatus.str.lower().eq("present"))
    visits=pack_events(d)
    visits["complete"]=visits.eventID.map(complete)
    return visits,n_source


def nz_visits(path):
    with ZipFile(path) as z:
        d=pd.read_csv(z.open("occurrence.txt"),sep="\t",low_memory=False,usecols=["eventID","eventDate","year",
            "decimalLongitude","decimalLatitude","coordinatePrecision","recordedBy","samplingProtocol",
            "sampleSizeValue","sampleSizeUnit","scientificName","occurrenceStatus","taxonRank"])
    n_source=len(d)
    d=d[d.year.between(2020,2025)&d.sampleSizeValue.eq(5)&d.sampleSizeUnit.eq("minutes")
        &d.samplingProtocol.eq("5 minute bird count")&d.coordinatePrecision.le(.0003)].copy()
    d=d.rename(columns={"decimalLongitude":"lon","decimalLatitude":"lat","recordedBy":"observer"})
    d["date"]=d.eventDate.str[:10]
    d["species"]=d.scientificName.str.extract(r"^([A-Z][a-z-]+ [a-z-]+)",expand=False).where(
               d.occurrenceStatus.str.lower().eq("present")&d.taxonRank.str.lower().isin(["species","subspecies"]))
    return pack_events(d),n_source


def pack_events(d):
    keys=["eventID","lon","lat","date","year","observer"]
    f=d.groupby(keys,sort=True,dropna=False).species.agg(lambda s:sorted(set(s.dropna()))).reset_index()
    return f[~f.eventID.duplicated(keep=False)].copy()


def france_visits(path,early=False,years=(2020,2021)):
    import hashlib
    cols=["eventDate","class","occurrenceStatus","taxonRank","recordedBy","scientificName","decimalLatitude",
          "decimalLongitude","coordinateUncertaintyInMeters","dataGeneralizations","InformationWithheld"]
    parts=[];n=0
    with ZipFile(path) as z,z.open("Occurrence.txt") as h:
        for d in pd.read_csv(h,sep=";",chunksize=150000,usecols=cols,low_memory=False):
            n+=len(d)
            date=d.eventDate.fillna("")
            err=pd.to_numeric(d.coordinateUncertaintyInMeters,errors="coerce")
            named=d.recordedBy.notna()&~d.recordedBy.fillna("").str.contains(
                r"\banonym|\binconnu|\bnon renseign|^Landes de Gascogne PNR$",case=False)
            lo,hi=("04-01","05-08") if early else ("05-09","06-15")
            d=d[date.str[:4].isin([str(y) for y in years])&date.str[5:10].between(lo,hi)
                &d["class"].eq("Aves") & named & d.InformationWithheld.isna() & d.dataGeneralizations.isna()
                &(d.coordinateUncertaintyInMeters.isna()|err.between(0,100))
                &d.decimalLongitude.between(-5.5,10)&d.decimalLatitude.between(41,52)].copy()
            d["species"]=d.scientificName.str.extract(r"^([A-Z][a-z-]+ [a-z-]+)",expand=False).where(
                      d.taxonRank.str.lower().isin(["species","subspecies"])&d.occurrenceStatus.eq("Présent"))
            parts.append(d[["decimalLongitude","decimalLatitude","recordedBy","eventDate","species"]].drop_duplicates())
    d=pd.concat(parts,ignore_index=True).rename(columns={"decimalLongitude":"lon","decimalLatitude":"lat",
                    "recordedBy":"observer","eventDate":"date"})
    events=d.groupby(["lon","lat","observer","date"],sort=True).species.agg(lambda s:sorted(set(s.dropna()))).reset_index()
    events["year"]=events.date.str[:4].astype(int)
    events["eventID"]=[hashlib.sha256(str(k).encode()).hexdigest()[:15]
                     for k in events[["lon","lat","observer","date"]].itertuples(index=False,name=None)]
    return events,n


def australian_visits(cache):
    records={}
    for q in json.loads((cache/"australia_queries.json").read_bytes()):
        for r in json.loads((cache/q["file"]).read_bytes()): records[r["key"]]=r
    d=pd.DataFrame(records.values())
    d=d[d.eventID.notna() & d.eventDate.str.len().ge(10) & d.decimalLatitude.notna() & d.decimalLongitude.notna()
         & d.coordinateUncertaintyInMeters.fillna(0).le(100) & d.dataGeneralizations.isna()
         & d.informationWithheld.isna()].copy()
    d["date"]=d.eventDate.str[:10];d["year"]=d.date.str[:4].astype(int)
    d=d.rename(columns={"decimalLongitude":"lon","decimalLatitude":"lat","recordedBy":"observer"})
    d["species"]=d.species.where(d.taxonRank.isin(["SPECIES","SUBSPECIES"])&d.occurrenceStatus.isin(["DETECTED","PRESENT"]))
    protocols=d.groupby("eventID").samplingProtocol.agg(lambda s:"|".join(sorted(set(s.dropna()))))
    f=pack_events(d)
    f["protocol"]=f.eventID.map(protocols)
    return f,len(records)


def nz_tracks(cache):
    import sys
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"docs/railway_edges/canopy_world"))
    import routes
    out=[]
    for name in ("NZ_north","NZ_south","NZ_east","NZ_main","NZ_wairarapa","NZ_stratford","NZ_wairoa","NZ_dargaville","NZ_otago"):
        f=cache/(name+".geojson")
        d=json.loads(f.read_bytes()) if f.exists() else routes.route(name)
        out.append((name,"former" if d["stop"] else "active",shape(d["geometry"])))
    return out


def fin_tracks(cache):
    import osmium
    archive=cache/"fin261130.osm.pbf"
    dst=cache/"fin_rails.json"
    if not dst.exists():
        rows=[]
        f=osmium.FileProcessor(str(archive)).with_locations().with_filter(osmium.filter.EntityFilter(osmium.osm.WAY))
        for w in f.with_filter(osmium.filter.KeyFilter("railway","abandoned:railway","disused:railway","razed:railway","dismantled:railway")):
            tag=w.tags.get("railway","")
            was=any(w.tags.get(k+":railway") in ("rail","narrow_gauge") for k in ("abandoned","disused","razed","dismantled"))
            if tag in ("abandoned","disused","razed","dismantled") or was:
                state="former"
            elif tag=="rail":
                state="active"
            else: continue
            coords=[(n.lon,n.lat) for n in w.nodes]
            if len(coords)>1:
                rows.append((w.id,state,coords))
        dst.write_text(json.dumps(rows,separators=(",",":")),encoding="utf8")
    grouped=defaultdict(list)
    original=json.loads(dst.read_bytes())
    for _,state,xy in original:
        grouped[state].append(xy)
    out=[]
    for state,ways in grouped.items():
        merged=linemerge(MultiLineString(ways))
        for i,line in enumerate(merged.geoms if merged.geom_type=="MultiLineString" else [merged]):
            out.append((f"FI_{state}_{i}",state,line))
    return out,original
