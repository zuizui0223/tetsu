"""Read observed STOC point visits and sample the annual 10 m land-cover product."""
import hashlib
import json
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from zipfile import ZipFile

import numpy as np
import pandas as pd
import fsspec
import requests
import tifffile
from pyproj import Transformer
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

GEO = Transformer.from_crs(4326, 2154, always_xy=True)
WGS = Transformer.from_crs(2154, 4326, always_xy=True)
GRID = Transformer.from_crs(4326, 6933, always_xy=True)
BEFORE = "https://static.data.gouv.fr/resources/donnees-reseau-ferroviaire-national-concatenees/20191104-095834/export.geojson"
AFTER = ("https://services.arcgis.com/d3voDfTFbHOCRwVR/ArcGIS/rest/services/"
         "Lignes_et_gares_du_réseau_ferré_national__SNCF_/FeatureServer/3/query")


def fetch_rails(before,after):
    if not before.exists():
        r=requests.get(BEFORE,timeout=90);r.raise_for_status()
        before.write_bytes(r.content)
    if not after.exists():
        def query(params):
            r=requests.get(AFTER,params=params,timeout=90);r.raise_for_status()
            return r.json()
        ids=query({"where":"1=1","returnIdsOnly":"true","f":"json"})["objectIds"]
        rows=[]
        for i in range(0,len(ids),180):
            rows.extend(query({"objectIds":",".join(map(str,ids[i:i+180])),
                               "outFields":"OBJECTID,code_ligne,statut,idgaia,lib_ligne,pkd,pkf",
                               "returnGeometry":"true","outSR":4326,"f":"geojson"})["features"])
        if len(rows)!=len(ids) or {r["properties"]["OBJECTID"] for r in rows}!=set(ids):
            raise ValueError("Incomplete 2023 rail layer")
        after.write_text(json.dumps(rows),encoding="utf8")
    if sha(before)!="4194bff8b044d43c112062be197eef353a7f74d7c81398eab855a0761b2bca48" or sha(after)!="a4132c9b58d47f7f50a8d6684d18c0d50ff6b3f97b8bfddf7a11ed0614ab873b":
        raise ValueError("Input rail snapshots differ from the directional analysis")


def sha(path):
    with path.open("rb") as stream:
        h = hashlib.sha256()
        for chunk in iter(lambda: stream.read(2**20), b""):
            h.update(chunk)
        return h.hexdigest()


def read_visits(stoc, cache):
    cache.mkdir(parents=True, exist_ok=True)
    digest = sha(stoc)
    if digest != "85ede3c89c94a6cda93b86517480d2b98fd8eb796f5e8b9f881993b62023bbf4":
        raise ValueError("STOC archive differs from the pinned source")
    target = cache / "stoc_two_visits_v2.pkl"
    if target.exists():
        return pd.read_pickle(target)
    parts = []
    cols = ["eventDate", "class", "taxonRank", "occurrenceStatus", "decimalLongitude",
            "decimalLatitude", "originalNameUsage", "scientificName", "recordedBy",
            "coordinateUncertaintyInMeters", "dataGeneralizations", "InformationWithheld"]
    with ZipFile(stoc) as z, z.open("Occurrence.txt") as stream:
        for d in pd.read_csv(stream, sep=";", chunksize=125000, usecols=cols, low_memory=False):
            date = d.eventDate.fillna("")
            named=d.recordedBy.notna() & ~d.recordedBy.fillna("").str.contains(
                r"\banonym|\binconnu|\bnon renseign|^Landes de Gascogne PNR$",case=False)
            uncertainty=pd.to_numeric(d.coordinateUncertaintyInMeters,errors="coerce")
            ok = (date.str[:4].isin(["2020", "2021"]) & date.str[5:10].between("04-01", "06-15")
                  & d["class"].eq("Aves") & d.occurrenceStatus.eq("Présent")
                  & d.taxonRank.isin(["Species", "Subspecies", "SubSpecies"])
                  & d.decimalLongitude.between(-5.5, 10) & d.decimalLatitude.between(41, 52)
                  & named & d.InformationWithheld.isna() & d.dataGeneralizations.isna()
                  & (d.coordinateUncertaintyInMeters.isna() | uncertainty.between(0,100)))
            p = d.loc[ok].copy()
            if p.empty:
                continue
            p["species"] = p.scientificName.str.extract(r"^([A-Z][a-z-]+ [a-z-]+)", expand=False)
            p = p.rename(columns={"eventDate":"date", "decimalLongitude":"lon",
                                  "decimalLatitude":"lat", "recordedBy":"observer"})
            parts.append(p[["date", "lon", "lat", "observer", "species"]].drop_duplicates())
    obs = pd.concat(parts, ignore_index=True).drop_duplicates()
    obs["year"] = obs.date.str[:4].astype(int)
    obs["late"] = obs.date.str[5:10].gt("05-08")
    keys = ["lon", "lat", "year", "observer"]
    visits = obs.groupby(keys+["late"]).date.min().rename("date").reset_index()
    chosen = obs.merge(visits, on=keys+["late","date"])
    wide = visits.pivot(index=keys, columns="late", values="date").dropna().reset_index()
    wide = wide.rename(columns={False:"early_date", True:"late_date"})
    # One observer per physical point/year, before inspecting lists or directions.
    wide = wide.sort_values(["lon","lat","year","observer"]).drop_duplicates(["lon","lat","year"])
    species = chosen.groupby(keys).species.agg(lambda s: tuple(sorted(s.dropna().unique())))
    wide = wide.join(species,on=keys).reset_index(drop=True)
    wide["x"],wide["y"] = GEO.transform(wide.lon,wide.lat)
    gx,gy = GRID.transform(wide.lon,wide.lat)
    wide["cell"] = list(zip(((gx+17400000)//200000).astype(int), ((gy+7400000)//200000).astype(int)))
    for date in ("early_date","late_date"):
        wide[date] = pd.to_datetime(wide[date]).dt.dayofyear
    wide.to_pickle(target)
    return wide


def sample_cover(requests_xy, cache, geographic=False):
    """Sample only necessary native COG blocks; preserve dated ETags and missing classes."""
    data = {}
    metadata = {}
    tiles = defaultdict(list)
    for year,x,y in sorted(requests_xy):
        lon,lat = (x,y) if geographic else WGS.transform(x,y)
        zone = int((lon+180)//6)+1
        band = "CDEFGHJKLMNPQRSTUVWX"[int((lat+80)//8)]
        tiles[year,zone,band].append((x,y,lon,lat))

    def tile(item):
        (year,zone,band),pts = item
        name = f"{zone:02}{band}_{year}"
        url = f"https://io-10m-annual-lulc.s3.amazonaws.com/{name}.tif"
        # The metadata and block cache refer to the same published object version.
        session = requests.Session()
        session.mount("https://",HTTPAdapter(max_retries=Retry(total=4,backoff_factor=1,
                      status_forcelist=(429,500,502,503,504))))
        h = session.head(url,timeout=50)
        h.raise_for_status()
        etag = h.headers["ETag"]
        local = cache/"blocks"/(name+"_"+etag.strip('"'))
        local.mkdir(exist_ok=True,parents=True)
        with fsspec.open(url, block_size=2**20, headers={"If-Match":etag}) as src, tifffile.TiffFile(src) as tf:
            page = tf.pages[0]
            x0,y0 = page.tags["ModelTiepointTag"].value[3:5]
            dx,dy = page.tags["ModelPixelScaleTag"].value[:2]
            epsg=(32600 if pts[0][3]>=0 else 32700)+zone
            assert dx == dy == 10 and int(tf.geotiff_metadata["ProjectedCSTypeGeoKey"]) == epsg
            xs,ys = Transformer.from_crs(4326,epsg,always_xy=True).transform(
                [p[2] for p in pts],[p[3] for p in pts])
            xs,ys=np.asarray(xs),np.asarray(ys)
            cols=np.floor((xs-x0)/dx).astype(int); rows=np.floor((y0-ys)/dy).astype(int)
            bh,bw = page.tilelength,page.tilewidth
            ncol = (page.imagewidth+bw-1)//bw
            out=np.zeros(len(pts),dtype=int)
            blocks=defaultdict(list)
            for i,(r,c) in enumerate(zip(rows,cols)):
                if 0<=r<page.imagelength and 0<=c<page.imagewidth:
                    blocks[(r//bh)*ncol+c//bw].append(i)
            for b,idx in blocks.items():
                f=local/f"{b}.bin"
                n=page.databytecounts[b]
                if not n:
                    continue
                if not f.exists():
                    start=page.dataoffsets[b]
                    resp=session.get(url,headers={"Range":f"bytes={start}-{start+n-1}","If-Match":etag},timeout=60)
                    resp.raise_for_status()
                    if resp.status_code!=206 or len(resp.content)!=n or resp.headers["ETag"]!=etag:
                        raise RuntimeError(f"Invalid COG range {name}/{b}")
                    f.write_bytes(resp.content)
                block=page.decode(f.read_bytes(),b)[0].reshape(bh,bw)
                out[idx]=block[rows[idx]%bh,cols[idx]%bw]
        return name,etag,{(year,x,y):int(v) for (x,y,_,_),v in zip(pts,out)}

    with ThreadPoolExecutor(max_workers=8) as pool:
        for name,etag,values in pool.map(tile,sorted(tiles.items())):
            metadata[name]=etag
            data.update(values)
    return data,metadata
