"""Create sensor-verified, species-resolved coordinate subsets, retaining source identity."""
import io,json,zipfile,sys,time
from pathlib import Path
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import numpy as np
w=Path('work/world_bird_gps')
meta={f['file']:f for f in json.loads((w/'files.json').read_bytes())}
needed=['timestamp','location-lat','location-long','individual-local-identifier','individual-taxon-canonical-name','sensor-type']
aliases={'taxon-canonical-name':'individual-taxon-canonical-name','sensor-type-id':'sensor-type'}
optional=['visible','manually-marked-outlier','algorithm-marked-outlier','event-id','study-name']
def process(path):
 fid=path.stem
 folder=w/'clean';folder.mkdir(exist_ok=True)
 out=folder/(fid+'.parquet');log=folder/(fid+'.json')
 if log.exists():return
 if fid not in meta:meta.update({f['file']:f for f in json.loads((w/'extra_files.json').read_bytes())})
 tmp=out.with_suffix('.work')
 writer=None
 stat={'source_rows':0,'gps_rows':0,'schemas':[]}
 z=zipfile.ZipFile(path) if path.suffix=='.zip' else None
 try:
  for name in ([n for n in z.namelist() if n.lower().endswith('.csv') and not n.startswith('__MACOSX')] if z else [path.name]):
   def op():return z.open(name) if z else path.open('rb')
   with op() as stream: cols=pd.read_csv(stream,nrows=0,encoding_errors='replace').columns
   mapping={k:v for k,v in aliases.items() if v not in cols and k in cols}
   cols=[mapping.get(c,c) for c in cols]
   if not set(needed)<=set(cols):
    stat['schemas'].append({'member':name,'missing':sorted(set(needed)-set(cols))});continue
   with op() as stream:
    for d in pd.read_csv(stream,usecols=lambda c:mapping.get(c,c) in needed+optional,dtype=str,keep_default_na=False,chunksize=200000,encoding_errors='replace'):
     d=d.rename(columns=mapping)
     stat['source_rows']+=len(d)
     valid=d['sensor-type'].str.lower().isin(['gps','gnss','653'])
     for field,bad in [('visible','false'),('manually-marked-outlier','true'),('algorithm-marked-outlier','true')]:
      if field in d:valid &= d[field].str.lower()!=bad
     d=d[valid].copy()
     x=pd.to_numeric(d['location-long'],errors='coerce');y=pd.to_numeric(d['location-lat'],errors='coerce')
     dates=pd.to_datetime(d.timestamp,utc=True,errors='coerce',format='mixed')
     final=pd.DataFrame(dict(lon=x,lat=y,time=dates,bird=d['individual-local-identifier'],species=d['individual-taxon-canonical-name'],study=d.get('study-name',meta[fid]['study'])))
     valid=x.between(-180,180)&y.between(-90,90)&~((x==0)&(y==0))&dates.notna()&final.bird.ne('')&final.species.ne('')
     final=final[valid]
     if final.empty:continue
     table=pa.Table.from_pandas(final,preserve_index=False)
     if writer is None:writer=pq.ParquetWriter(tmp,table.schema,compression='zstd')
     writer.write_table(table);stat['gps_rows']+=len(final)
  if writer:
   writer.close();writer=None;tmp.replace(out)
  log.write_text(json.dumps(stat))
 finally:
  if writer:writer.close()
  if z:z.close()
if __name__=='__main__':
 import concurrent.futures
 while True:
  files=[p for p in (w/'raw').glob('*') if p.suffix in ('.zip','.csv') and not (w/'clean'/(p.stem+'.json')).exists()]
  with concurrent.futures.ThreadPoolExecutor(3) as e:list(e.map(process,files))
  if (w/'retry_finished.json').exists() and not files:
   (w/'clean_finished').touch();break
  time.sleep(4)
