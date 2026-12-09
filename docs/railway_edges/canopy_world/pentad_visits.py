"""Extract full-protocol SABAP visits for the six original South African cells."""
import gzip
import hashlib
import json
import uuid
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq
from pyarrow.fs import S3FileSystem

from archived_birds import bounds, h3
from community import CACHE, HERE, SALT, low_names
from land import coarse

ROUTES = ("ZA_knysna", "ZA_barkly", "ZA_bellville")
YEARS = (2018, 2025)
ATLAS = uuid.UUID("906e6978-e292-4a8b-9c39-adf6bb0f3323").bytes
FIELDS = ["datasetKey", "species", "year", "month", "day", "decimalLatitude",
          "decimalLongitude", "recordedBy", "occurrenceStatus", "occurrenceID"]

def extract():
    screen = json.loads((HERE / "screen.json").read_bytes())
    cells = {tuple(e["cell"]) for route in ROUTES for e in screen[route]["env"]}
    boxes = {c: bounds(c) for c in cells}
    parents = set()
    for w,s,e,n in boxes.values():
        poly = h3.LatLngPoly([(s,w),(n,w),(n,e),(s,e)])
        parents.update(h3.cell_to_parent(x,0) for x in h3.polygon_to_cells_experimental(poly,4,contain="overlap"))
        parents.update(h3.polygon_to_cells_experimental(poly,0,contain="overlap"))
    parent_dirs = {f"h3_r0={h3.str_to_int(x)}" for x in parents}
    manifest = json.loads((HERE / "archive_sources.json").read_bytes())
    paths = [r["key"] for r in manifest["objects"] if r["key"].split("/")[-2] in parent_dirs]
    assert parent_dirs == {p.split("/")[-2] for p in paths}
    fs = S3FileSystem(anonymous=True, region="us-east-1", request_timeout=120)
    low = low_names()
    parts = CACHE / "pentad_visit_parts"
    parts.mkdir(exist_ok=True)
    def read(path):
        dest = parts / (hashlib.sha256(path.encode()).hexdigest()[:24]+".json.gz")
        if dest.exists():
            return dest
        visits = {}
        with fs.open_input_file(path) as src:
            pf = pq.ParquetFile(src, pre_buffer=True)
            positions = {pf.metadata.row_group(0).column(i).path_in_schema:i for i in range(pf.metadata.num_columns)}
            def period(rg, col):
                st = rg.column(positions[col]).statistics
                return (st.min, st.max) if st and st.has_min_max else (-float("inf"),float("inf"))
            groups = []
            for i in range(pf.num_row_groups):
                rg = pf.metadata.row_group(i)
                a,b = period(rg,"year")
                x0,x1 = period(rg,"decimalLongitude")
                y0,y1 = period(rg,"decimalLatitude")
                if any(a<=y<=b for y in YEARS) and any(x1>=w and x0<e and y1>=s and y0<n for w,s,e,n in boxes.values()):
                    groups.append(i)
            for batch in pf.iter_batches(row_groups=groups,columns=FIELDS,batch_size=40000):
                ds = batch["datasetKey"].storage
                mask = pc.and_(pc.equal(ds, pa.scalar(ATLAS,ds.type)),pc.is_in(batch["year"],value_set=pa.array(YEARS,type=batch["year"].type)))
                mask = pc.and_(mask,pc.less_equal(batch["month"],11))
                mask = pc.and_(mask,pc.starts_with(batch["occurrenceID"],"urn:fiao:sabap2:fullprot:"))
                for v in batch.filter(mask).to_pylist():
                    x,y = v["decimalLongitude"],v["decimalLatitude"]
                    c = coarse((x,y))
                    if c not in cells:
                        continue
                    w,s,e,n = boxes[c]
                    margin = 2.5/60+.001
                    if not (w+margin<=x<e-margin and s+margin<=y<n-margin):
                        continue
                    obs = v["recordedBy"] or []
                    if len(obs)!=1 or not v["day"] or v["occurrenceStatus"] not in ("PRESENT","DETECTED"):
                        continue
                    person = obs[0].strip().casefold()
                    date = f'{v["year"]:04d}-{v["month"]:02d}-{v["day"]:02d}'
                    def token(value):
                        return hashlib.blake2b(value.encode(),key=SALT,digest_size=8).hexdigest()
                    key = (token(f"{date}/{y}/{x}/{person}"), token(person),date,x,y)
                    species = visits.setdefault(key,set())
                    name = (v["species"] or "").lower()
                    if name in low:
                        species.add(name)
        tmp = dest.with_suffix(".tmp")
        with gzip.open(tmp,"wt") as f:
            json.dump([[*v,sorted(s)] for v,s in sorted(visits.items())],f)
        tmp.replace(dest)
        return dest
    visits = {}
    with ThreadPoolExecutor(4) as pool:
        for i,path in enumerate(pool.map(read,paths),1):
            with gzip.open(path,"rt") as f:
                for vid,observer,date,x,y,names in json.load(f):
                    key = (vid,observer,date,x,y)
                    visits.setdefault(key,set()).update(names)
            print(i,len(paths),len(visits),flush=True)
    with gzip.open(CACHE/"za_pentad_visits.json.gz","wt") as f:
        json.dump([[*k,sorted(s)] for k,s in sorted(visits.items())],f)

if __name__ == "__main__":
    extract()
