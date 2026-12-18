"""Read original bird occurrence rows from the spatially partitioned August 2026 GBIF archive."""
import gzip,hashlib,json,sys,uuid
from collections import Counter,defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import pyarrow as pa,pyarrow.compute as pc,pyarrow.parquet as pq
from pyarrow.fs import S3FileSystem,FileSelector
from community import CACHE,HERE,TF,SALT,low_names
from land import coarse
sys.path.append(str(CACHE/"pylibs"))
import h3

SOURCE="gbif-public-data/development/2026-08-01-DWCA/occurrence/p_taxon_h3"
IDS={"eBird":"4fa7b334-ce0d-4e88-aaae-2e0c138d049e","atlas":"906e6978-e292-4a8b-9c39-adf6bb0f3323"}
NAMES={uuid.UUID(v).bytes:k for k,v in IDS.items()}
AREAS=("NZ_stratford","NZ_otago","NZ_north","ZA_knysna","ZA_barkly","ZA_bellville")
YEARS=(2018,2021,2022,2025)
COLS=["gbifID","datasetKey","species","year","month","day","decimalLatitude","decimalLongitude","recordedBy","occurrenceStatus","eventID","occurrenceID"]
def bounds(c):
    x,y=c
    return (*TF.transform(x*2e5-174e5,y*2e5-74e5),*TF.transform((x+1)*2e5-174e5,(y+1)*2e5-74e5))

def run():
    low=low_names();low_arrow=pa.array(sorted(low))
    folders=CACHE/"archive_visit_parts";folders.mkdir(exist_ok=True)
    fs=S3FileSystem(anonymous=True,region="us-east-1",request_timeout=110)
    areas={r:[tuple(c) for c in json.loads((CACHE/(r+"_esri.json")).read_bytes())["pair"]] for r in AREAS}
    cells={c:bounds(c) for pp in areas.values() for c in pp};parents=set()
    for w,b,e,n in cells.values():
        poly=h3.LatLngPoly([(b,w),(n,w),(n,e),(b,e)])
        parents.update(h3.cell_to_parent(q,0) for q in h3.polygon_to_cells_experimental(poly,4,contain="overlap"))
        parents.update(h3.polygon_to_cells_experimental(poly,0,contain="overlap"))
    orders=[o.path for o in fs.get_file_info(FileSelector(SOURCE)) if o.base_name.startswith("taxonpartition=Animalia_Chordata_Aves")]
    parents=sorted(h3.str_to_int(h) for h in parents)
    def files(o):
        return [i.path for p in parents for i in fs.get_file_info(FileSelector(f"{o}/h3_r0={p}",allow_not_found=True)) if i.path.endswith(".parquet")]
    with ThreadPoolExecutor(5) as ex:paths=sorted(set(k for r in ex.map(files,orders) for k in r))
    assert paths and len(orders)>3
    def scan(path):
        target=folders/(hashlib.sha256(path.encode()).hexdigest()[:24]+".json.gz")
        if target.exists():return target
        rows=[];total=0
        with fs.open_input_file(path) as f:
            pf=pq.ParquetFile(f,pre_buffer=True)
            positions={pf.metadata.row_group(0).column(i).path_in_schema:i for i in range(pf.metadata.num_columns)}
            keep=[]
            def span(rg,c):
                s=rg.column(positions[c]).statistics
                return (s.min,s.max) if s and s.has_min_max else (float("-inf"),float("inf"))
            for i in range(pf.num_row_groups):
                grp=pf.metadata.row_group(i);x0,x1=span(grp,"decimalLongitude");y0,y1=span(grp,"decimalLatitude")
                a,b=span(grp,"year")
                if any(a<=y<=b for y in YEARS) and any(x1>=w and x0<e and y1>=s and y0<n for w,s,e,n in cells.values()):
                    keep.append(i)
            for batch in pf.iter_batches(batch_size=32000,row_groups=keep,columns=COLS):
                ds=batch["datasetKey"].storage
                subset=pc.and_(pc.is_in(ds,value_set=pa.array(list(NAMES),type=ds.type)),
                               pc.is_in(batch["year"],value_set=pa.array(YEARS,type=batch["year"].type)))
                subset=pc.and_(subset,pc.is_in(pc.utf8_lower(batch["species"]),value_set=low_arrow))
                lon,lat=batch["decimalLongitude"],batch["decimalLatitude"]
                mask=None
                for w,s,e,n in cells.values():
                    a=pc.and_(pc.and_(pc.greater_equal(lon,w),pc.less(lon,e)),pc.and_(pc.greater_equal(lat,s),pc.less(lat,n)))
                    mask=a if mask is None else pc.or_(mask,a)
                filtered=batch.filter(pc.and_(mask,subset));total+=filtered.num_rows
                for v in filtered.to_pylist():
                    c=coarse((v["decimalLongitude"],v["decimalLatitude"]));assert c in cells
                    provider=NAMES[v["datasetKey"].bytes];observers=v["recordedBy"] or []
                    if len(observers)!=1 or v["occurrenceStatus"] not in ("PRESENT","DETECTED"):continue
                    person=observers[0];sp=v["species"].lower()
                    if not v["day"] or not v["month"]:continue
                    date=f'{v["year"]:04d}-{v["month"]:02d}-{v["day"]:02d}'
                    if provider=="eBird":
                        if not person.startswith("obsr"):continue
                        unit=f'{date}/{v["decimalLatitude"]}/{v["decimalLongitude"]}/{person}'
                    else:
                        if not (v["occurrenceID"] or "").startswith("urn:fiao:sabap2:fullprot:"):continue
                        w,s,e,n=cells[c];margin=2.5/60+.001
                        if not(w+margin<=v["decimalLongitude"]<e-margin and s+margin<=v["decimalLatitude"]<n-margin):continue
                        person=person.strip().casefold();unit=f'{date}/{v["decimalLatitude"]}/{v["decimalLongitude"]}/{person}'
                    h=hashlib.blake2b(person.encode(),key=SALT,digest_size=8).hexdigest()
                    sid=hashlib.blake2b(unit.encode(),key=SALT,digest_size=8).hexdigest()
                    rows.append([provider,c,sp,h,date,sid,v["gbifID"]])
        tmp=target.with_suffix(".tmp")
        with gzip.open(tmp,"wt") as fh:json.dump(dict(path=path,candidates=total,records=rows),fh)
        tmp.replace(target)
        return target
    print("archive objects",len(paths),"base hexagons",len(parents),"taxonomic partitions",len(orders),flush=True)
    with ThreadPoolExecutor(3) as ex:
        parts=[]
        for i,t in enumerate(ex.map(scan,paths),1):
            parts.append(t)
            if i%25==0:print("read",i,len(paths),flush=True)
    seen=set();data=defaultdict(dict);origin=[]
    for p in parts:
        with gzip.open(p,"rt") as f:d=json.load(f)
        origin.append(dict(key=d["path"],candidate_rows=d["candidates"],retained_rows=len(d["records"])))
        for ds,c,sp,h,date,unit,gid in d["records"]:
            assert gid not in seen;seen.add(gid);data[ds,tuple(c),int(date[:4])][unit,sp]=(sp,h,date,unit)
    for ds in IDS:
        dest=CACHE/("archive_"+ds);dest.mkdir(exist_ok=True)
        for c in cells:
            for y in YEARS:
                rec=sorted(data[ds,c,y].values())
                with gzip.open(dest/f"{c[0]}_{c[1]}_{y}.json.gz","wt") as f:json.dump(dict(records=rec),f)
    (HERE/"archive_sources.json").write_text(json.dumps(dict(snapshot="2026-08-01",doi="10.15468/dl.8yrbe7",taxonomic_prefixes=orders,h3_r0=parents,objects=origin),indent=1))
    print("complete",len(seen),"unique retained occurrence IDs",flush=True)

if __name__=="__main__":run()
