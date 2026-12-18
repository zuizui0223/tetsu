from pathlib import Path
import json,requests,pandas as pd,pyarrow.parquet as pq
from concurrent.futures import ThreadPoolExecutor
w=Path('work/world_bird_gps');p=w/'taxon_checks.json';cache=json.loads(p.read_bytes()) if p.exists() else {}
s=set()
for f in (w/'clean').glob('*.parquet'):
 # dictionary values are the same within files except mixed-species packages.
 for b in pq.ParquetFile(f).iter_batches(columns=['species'],batch_size=300000):
  s.update(b.column(0).unique().to_pylist())
def lookup(n):
 r=requests.get('https://api.gbif.org/v1/species/match',params={'name':n,'strict':'true'},timeout=25);r.raise_for_status()
 d=r.json();return n,{k:d.get(k) for k in ('canonicalName','species','class','confidence','matchType','usageKey','status')}
with ThreadPoolExecutor(4) as e:cache.update(e.map(lookup,s-set(pd.read_csv(w/'traits.csv').species)-set(cache)))
p.write_text(json.dumps(cache,indent=2));print(cache.keys())
