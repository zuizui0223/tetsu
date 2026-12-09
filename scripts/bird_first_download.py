"""Download pinned regional rail and public bird survey archives using checked HTTP ranges."""
import argparse
import time
import os
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

BASE="https://download.geofabrik.de/"
SOURCES={"taiwan.zip":"https://ipt.taibif.tw/archive.do?r=bbstaiwan_dataset",
         "birdata.zip":"https://dwca-exports.ala.org.au/dr359.zip",
         "nps.csv":"https://irma.nps.gov/DataStore/DownloadFile/761230"}
for year in ("20","23"):
    SOURCES[f"tw{year}.pbf"]=BASE+f"asia/taiwan/taiwan-{year}0101.osm.pbf"
SOURCES["pennsylvania20.pbf"]=BASE+"north-america/us/pennsylvania/pennsylvania-200101.osm.pbf"


def session():
    s=requests.Session()
    s.mount("https://",HTTPAdapter(max_retries=Retry(total=5,backoff_factor=1,status_forcelist=(429,500,502,503,504))))
    return s


def download(url, dest):
    with session() as s:
        r=s.get(url,headers={"Range":"bytes=0-0"},stream=True,timeout=60)
        r.raise_for_status()
        if r.status_code!=206:
            with dest.with_suffix(".partial").open("wb") as f:
                for block in r.iter_content(2**20):f.write(block)
            os.replace(dest.with_suffix(".partial"),dest)
            return
        size=int(r.headers["Content-Range"].split("/")[-1]);etag=r.headers.get("ETag");r.close()
    temp=dest.with_suffix(".partial")
    chunk=1024*1024
    stamps=dest.parent/(dest.name+".parts")
    stamps.mkdir(exist_ok=True)
    stamp=stamps/"version"
    version=str((url,etag,size,chunk))
    if not stamp.exists() or stamp.read_text()!=version or not temp.exists():
        with temp.open("wb") as f:f.truncate(size)
        for marker in stamps.glob("*.ok"):marker.unlink()
        stamp.write_text(version)
    def piece(start):
        marker=stamps/(str(start)+".ok")
        if marker.exists():return
        end=min(size,start+chunk)-1
        headers={"Range":f"bytes={start}-{end}"}
        if etag:headers["If-Match"]=etag
        for attempt in range(8):
            try:
                with session() as s:
                    r=s.get(url,headers=headers,timeout=(15,25))
                    r.raise_for_status()
                    if (r.status_code!=206 or r.headers.get("Content-Range")!=f"bytes {start}-{end}/{size}"
                            or len(r.content)!=end-start+1 or r.headers.get("ETag")!=etag):
                        raise ValueError(f"Range or source version changed at {start}")
                    with temp.open("r+b") as f:
                        f.seek(start);f.write(r.content)
                    marker.touch()
                return
            except requests.RequestException:
                if attempt==7:raise
                time.sleep(min(attempt+1,4))
    with ThreadPoolExecutor(6) as pool:list(pool.map(piece,range(0,size,chunk)))
    os.replace(temp,dest)
    print(dest.name,size,flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("cache",type=Path)
    p.add_argument("keys",nargs="+",choices=SOURCES)
    a=p.parse_args();a.cache.mkdir(exist_ok=True,parents=True)
    for key in a.keys:
        if not (a.cache/key).exists():download(SOURCES[key],a.cache/key)
