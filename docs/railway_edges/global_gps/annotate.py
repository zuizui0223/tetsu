"""Annotate validated positions with 250 m proximity to a global mapped rail segment.

Run after building the 16 spatial index shards. Distances use local UTM; polar
positions beyond the standard UTM domain are marked missing, not far from rail.
"""
from functools import lru_cache
from pathlib import Path
import time,json
import numpy as np
import shapely
from pyproj import Transformer
import pyarrow as pa
import pyarrow.parquet as pq
from rails import tile,w

@lru_cache(maxsize=18)
def index(t):
 zone=int(t%60)+1
 north=(t//60)*4-90+2>=0
 tr=Transformer.from_crs(4326,(32600 if north else 32700)+zone,always_xy=True)
 cache=w/'projected_rail'/f'{t}.parquet'
 if cache.exists():
  return shapely.STRtree(shapely.from_wkb(pq.read_table(cache).column('wkb').to_numpy())),tr
 pieces=[]
 for f in (w/'tile_rail'/str(t)).glob('*.parquet'):
  pieces.extend(pq.read_table(f).column('wkb').to_pylist())
 if not pieces:return None,tr
 lines=shapely.from_wkb(pieces)
 projected=shapely.transform(lines,tr.transform,interleaved=False)
 cache.parent.mkdir(exist_ok=True)
 pq.write_table(pa.table({'wkb':shapely.to_wkb(projected)}),cache.with_suffix('.tmp'),compression='zstd')
 cache.with_suffix('.tmp').replace(cache)
 return shapely.STRtree(projected),tr
def near_rail(tree,x,y):
 # A 100-m square is at most sqrt(2)*50 m from its centre. Only squares
 # intersecting the 250-m threshold need an exact query per original fix.
 cells,inverse=np.unique(np.stack([np.floor(x/100),np.floor(y/100)],axis=1).astype('int32'),axis=0,return_inverse=True)
 centres=shapely.points(cells[:,0]*100.+50,cells[:,1]*100.+50)
 radius=np.sqrt(5000.)+1e-6
 outer=np.zeros(len(cells),dtype=bool);inner=outer.copy()
 outer[tree.query(centres,predicate='dwithin',distance=250+radius)[0]]=True
 outer_ids=np.flatnonzero(outer)
 if len(outer_ids):
  inner[outer_ids[tree.query(centres[outer_ids],predicate='dwithin',distance=250-radius)[0]]]=True
 result=inner[inverse]
 unresolved=np.flatnonzero(outer[inverse]&~result)
 if len(unresolved):
  pts=shapely.points(x[unresolved],y[unresolved])
  result[unresolved[tree.query(pts,predicate='dwithin',distance=250)[0]]]=True
 return result
def annotate(f):
 d=w/'marked';d.mkdir(exist_ok=True);out=d/f.name
 if out.exists():return
 writer=None
 try:
  for b in pq.ParquetFile(f).iter_batches(batch_size=150000):
   lon=b.column('lon').to_numpy();lat=b.column('lat').to_numpy()
   ids=tile(lon,lat);near=np.zeros(len(ids),dtype=bool)
   valid=(lat>=-80)&(lat<=84)&(abs(lon)<179.9)
   for t in np.unique(ids[valid]):
    r=np.flatnonzero((ids==t)&valid)
    tree,tr=index(int(t))
    if tree is None:continue
    x,y=tr.transform(lon[r],lat[r])
    near[r]=near_rail(tree,x,y)
   tab=pa.Table.from_batches([b]).append_column('near',pa.array(near,mask=~valid))
   if writer is None:writer=pq.ParquetWriter(out.with_suffix('.work'),tab.schema,compression='zstd')
   writer.write_table(tab)
 finally:
  if writer:writer.close()
 out.with_suffix('.work').replace(out)
if __name__=='__main__':
 while len(list((w/'tile_rail').glob('*.done')))<16:time.sleep(5)
 while True:
  pending=[f for f in (w/'clean').glob('*.parquet') if not (w/'marked'/f.name).exists()]
  for f in sorted(pending,key=lambda p:p.stat().st_size):annotate(f)
  if (w/'clean_finished').exists() and not pending:break
  time.sleep(4)


