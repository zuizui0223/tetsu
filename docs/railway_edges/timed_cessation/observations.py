"""Acquire primary iNaturalist records for fixed survey windows in matched 200-km pairs.

Run with --cache DIRECTORY. Cache individual IDs locally. Export only aggregate data.
"""
import argparse
import csv
import gzip
import hashlib
import io
import json
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import requests
from pyproj import Transformer
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

HERE = Path(__file__).resolve().parent
REGIONS = {"ES_stop": ((85, 60), (86, 60)), "ES_live": ((83, 59), (84, 59)),
           "JP_stop": ((155, 61), (155, 62)), "JP_live": ((156, 61), (156, 62)),
           "SK_stop": ((150, 57), (151, 57)), "SK_live": ((152, 58), (153, 58))}
YEARS = {"ES": ((2019, 2020), (2022, 2023), (2024, 2025)),
         "JP": ((2017, 2018), (2020, 2021), (2022, 2023)),
         "SK": ((2016, 2017), (2019, 2020), (2021, 2022))}
TF = Transformer.from_crs(6933, 4326, always_xy=True)
AVONET = "https://raw.githubusercontent.com/BrentPease1/alan/34baf9b9241d3c2d55b92287412294cc128b0f72/data/traits/avonet.csv"
API = "https://api.inaturalist.org/v2/observations"
SALT = b"tetsu-railstatus-observer-split-v1"
FIELDS = "id,location,positional_accuracy,observed_on,user.id,taxon.id,taxon.name,taxon.rank"


def get(session, url, params):
    r = session.get(url, params=params, timeout=80)
    r.raise_for_status()
    return r.json()


def low_birds(session, base, low):
    found = set()
    page = 1
    count = 0
    while True:
        d = get(session, API + "/species_counts", dict(base, taxon_id=3, page=page, per_page=200,
                fields="count,taxon.id,taxon.name,taxon.rank"))
        for row in d["results"]:
            t = row["taxon"]
            if " ".join(t["name"].lower().split()[:2]) in low:
                found.add(t["id"])
        count += len(d["results"])
        if count >= d["total_results"]:
            assert count == d["total_results"]
            return sorted(found)
        assert d["results"]
        page += 1
        time.sleep(1)


def acquire(job, cache, low):
    cell, years, group = job
    key = "_".join(map(str, (*cell, *years, group)))
    dest = cache / (key + ".json.gz")
    if dest.exists():
        return
    session = requests.Session()
    session.mount("https://", HTTPAdapter(max_retries=Retry(total=5, backoff_factor=2,
                  status_forcelist=[429, 500, 502, 503, 504])))
    x, y = cell
    left = x * 200000 - 17400000
    bottom = y * 200000 - 7400000
    w, b = TF.transform(left, bottom)
    e, n = TF.transform(left + 200000, bottom + 200000)
    base = dict(swlng=w, swlat=b, nelng=e, nelat=n, year=",".join(map(str, years)),
                quality_grade="research", photos="true", acc_below=1001)
    if group == "low":
        ids = low_birds(session, base, low)
        chunks = [ids[i:i+35] for i in range(0, len(ids), 35)]
    else:
        if not group.endswith("_all"):
            base["day"] = "5,15,25"
        chunks = [[47126 if group.startswith("plants") else 47224]]
    records = {}
    enumerated = 0
    for chunk in chunks:
        last = 0
        scanned = 0
        while True:
            params = dict(base, taxon_id=",".join(map(str, chunk)), per_page=200,
                          id_above=last, fields=FIELDS, order_by="id", order="asc")
            data = get(session, API, params)
            if not last:
                expected = data["total_results"]
            rows = data["results"]
            for row in rows:
                assert row["id"] > last
                last = row["id"]
                scanned += 1
                date = row["observed_on"]
                assert int(date[:4]) in years
                if "day" in base:
                    assert int(date[-2:]) in (5, 15, 25)
                if not row.get("location") or row.get("positional_accuracy") is None:
                    continue
                lat, lon = map(float, row["location"].split(","))
                if not (w <= lon < e and b <= lat < n and 0 <= row["positional_accuracy"] <= 1000):
                    continue
                t = row.get("taxon") or {}
                name = " ".join(t.get("name", "").lower().split()[:2])
                if t.get("rank") not in ("species", "subspecies", "variety", "form") or " " not in name:
                    continue
                if group == "low" and name not in low:
                    continue
                uid = (row.get("user") or {}).get("id")
                if uid:
                    observer = hashlib.blake2b(str(uid).encode(), key=SALT, digest_size=8).hexdigest()
                    records[last] = (name, observer, date)
            if len(rows) < 200:
                break
            time.sleep(2)
        assert scanned == expected, (key, scanned, expected)
        enumerated += scanned
    tmp = dest.with_suffix(".tmp")
    with gzip.open(tmp, "wt", encoding="utf8") as f:
        json.dump(dict(key=key, enumerated=enumerated, records=records), f)
    tmp.replace(dest)
    print(key, enumerated, len(records), flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache", required=True, type=Path)
    ap.add_argument("--groups", nargs="+", default=["low", "plants", "butterflies"])
    ap.add_argument("--countries", nargs="+", default=["ES", "JP"])
    ap.add_argument("--event-year",action="store_true")
    args = ap.parse_args()
    args.cache.mkdir(exist_ok=True, parents=True)
    data = requests.get(AVONET, timeout=45).content
    assert hashlib.sha256(data).hexdigest() == "a8f0e0c889a05485f306029433cd45068836324e2bc6cf5b1ed8e34417f3d5fe"
    low = set()
    for row in csv.DictReader(io.StringIO(data.decode("utf-8-sig"))):
        try:
            if 0 <= float(row["Hand-Wing.Index"]) < 21:
                low.add(row["Species1"].strip().lower())
        except ValueError:
            pass
    jobs = [(c, ys, g) for g in args.groups for name, pair in REGIONS.items()
            if name[:2] in args.countries for ys in YEARS[name[:2]] for c in pair]
    if args.event_year:
        jobs=[(c,(YEARS[name[:2]][0][-1]+1,),g) for g in args.groups for name,pair in REGIONS.items()
              if name[:2] in args.countries for c in pair]
    with ThreadPoolExecutor(3) as pool:
        list(pool.map(lambda j: acquire(j, args.cache, low), jobs))
