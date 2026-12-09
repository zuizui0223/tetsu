"""Partition all dated Overture rail shards by padded UTM zone and 4-degree latitude bands."""
from pathlib import Path
import time
import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import shapely
w=Path('work/world_bird_gps')
def tile(x,y):
 return np.clip(np.floor((x+180)/6).astype(int),0,59)+60*np.floor((y+90)/4).astype(int)
def split(path):
 done=w/'tile_rail'/(path.stem+'.done')
 if done.exists():return
 tabs={}
 for batch in pq.ParquetFile(path).iter_batches(batch_size=30000,columns=['geometry']):
  v=batch.column(0).to_numpy(zero_copy_only=False);g=shapely.from_wkb(v);b=shapely.bounds(g)
  good=np.isfinite(b).all(axis=1)
  b=b[good];v=v[good]
  x0=np.clip(np.floor((b[:,0]+180-.09)/6).astype(int),0,59)
  x1=np.clip(np.floor((b[:,2]+180+.09)/6).astype(int),0,59)
  y0=np.floor((b[:,1]+90-.09)/4).astype(int);y1=np.floor((b[:,3]+90+.09)/4).astype(int)
  t0=x0+60*y0
  for t in np.unique(t0):tabs.setdefault(t,[]).extend(v[t0==t])
  for i in np.where((x0!=x1)|(y0!=y1))[0]:
   for y in range(y0[i],y1[i]+1):
    for x in range(x0[i],x1[i]+1):
     if (x,y)!=(x0[i],y0[i]):tabs.setdefault(x+60*y,[]).append(v[i])
 for t,vs in tabs.items():
  folder=w/'tile_rail'/str(t);folder.mkdir(exist_ok=True,parents=True)
  pq.write_table(pa.table({'wkb':vs}),folder/(path.stem+'.parquet'),compression='zstd')
 done.write_text(str(pq.ParquetFile(path).metadata.num_rows))
if __name__=='__main__':
 while len(list((w/'tile_rail').glob('*.done')))<16:
  for p in (w/'rail').glob('*/*.parquet'):
   try:split(p)
   except (pa.ArrowInvalid,OSError):pass
  time.sleep(3)
