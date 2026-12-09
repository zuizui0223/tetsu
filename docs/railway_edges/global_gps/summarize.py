"""Summarise unique study/individual/timestamp GPS, without joining different archives by animal ID alone."""
import json,os,hashlib,shutil
from pathlib import Path
import duckdb
import numpy as np
import geopandas as gp
import shapely
import pandas as pd

w=Path('work/world_bird_gps'); output=w/'summary';output.mkdir(exist_ok=True)
con=duckdb.connect()
con.execute(f"set threads=2;set partitioned_write_max_open_files=12;set preserve_insertion_order=false;set memory_limit='1500MB';set temp_directory='work/world_bird_gps/scratch_{os.getpid()}'")
traits=pd.read_csv(w/'traits.csv')
files=list((w/'marked').glob('*.parquet'))
con.from_parquet([str(f) for f in files]).create_view('records')
# Keep exact valid avian names. Additional names from avian package metadata can
# remain unscored when the AVONET taxonomy tables have no exact match.
known={s for a in json.loads((w/'selected.json').read_bytes()) for s in a['species']}
checks=json.loads((w/'taxon_checks.json').read_bytes())
known.update(n for n,v in checks.items() if v.get('class')=='Aves' and v.get('matchType')=='EXACT')
avian=sorted(set(traits.species)|known)
con.register('avian',pd.DataFrame({'species':avian}))
countries=gp.read_file(w/'countries.zip')
land=shapely.STRtree(countries.geometry.to_numpy())
sub=con.sql('select species,count(*) n from records semi join avian using(species) group by species').df()
summary=[];region=[];by_study=[]
for sp,n in sub.itertuples(index=False,name=None):
 buckets=max(1,int(np.ceil(n/1600000)))
 spool=w/'spatial_summary_partitions'/hashlib.sha1(sp.encode()).hexdigest()
 if buckets>1:
  spool.mkdir(parents=True,exist_ok=True)
  if not (spool/'ready').exists():
   con.execute(f"copy (select study,bird,time,lon,lat,near,hash(study,bird)%{buckets} as bucket from records where species=?) to '{spool.as_posix()}' (format parquet, partition_by(bucket), row_group_size 8192,overwrite_or_ignore)",[sp])
   (spool/'ready').touch()
 print(sp,n,buckets,flush=True)
 for bucket in range(buckets):
  if buckets>1:
   portion=list((spool/f'bucket={bucket}').glob('*.parquet'))
   if not portion:continue
   con.from_parquet([str(p) for p in portion]).create_view('portion',replace=True)
  else:
   con.sql("select * from records where species=$sp",params={'sp':sp}).create_view('portion',replace=True)
  # The same study can be published in more than one package. Identical events
  # with the same study and bird label contribute only once.
  con.execute("""create or replace temp table uniq as
  select study,bird,time,min(lon) lon,min(lat) lat,bool_or(near) near
  from portion group by study,bird,time
  having min(lon)=max(lon) and min(lat)=max(lat)""")
  # Temporal order includes far-away fixes. A sparse pair cannot jump over a
  # recorded intervening fix. Distances and speeds describe endpoint chords.
  con.execute("""create or replace temp table steps as
  with prev as (select *,lag(time) over win prevtime,lag(lat) over win prevlat,
  lag(lon) over win prevlon,lag(near) over win prevnear from uniq
  window win as (partition by study,bird order by time)),
  lengths as (select *,epoch(time-prevtime) sec,
   12742000*asin(sqrt(least(1.0,pow(sin(radians(lat-prevlat)/2),2)+
   cos(radians(lat))*cos(radians(prevlat))*pow(sin(radians(lon-prevlon)/2),2)))) metres from prev)
  select *,coalesce(near and prevnear and sec between 5 and 300 and metres between 50 and 1000
  and metres/nullif(sec,0) between 3 and 35,false) eligible from lengths""")
  a=con.sql("""select study,count(*) fixes,count(distinct bird) individuals,countif(near) near_fixes,
  countif(near is null) outside_domain,count(distinct bird) filter(where near) near_individuals,
  countif(sec between 5 and 300) short_intervals,countif(near and prevnear and sec between 5 and 300) short_near_intervals,countif(eligible) close_steps,count(distinct bird) filter(where eligible) step_individuals,
  min(time) first_fix,max(time) last_fix from steps group by study""").df()
  a['species']=sp;by_study.extend(a.to_dict('records'))
  # Confirm continental presence using real fixes (one per study and 1-degree
  # square in each support class), without extrapolating a square's centre.
  b=con.sql("""select study,eligible,coalesce(near,false) near,first(struct_pack(x:=lon,y:=lat) order by time,bird) coord
  from steps group by study,eligible,coalesce(near,false),floor(lon),floor(lat)""").df()
  x=[p['x'] for p in b.coord];y=[p['y'] for p in b.coord]
  ix=land.query(shapely.points(x,y),predicate='intersects')
  for row,ci in zip(*ix):
   c=countries.iloc[ci]
   region.append((sp,b.study.iloc[row],c.ADMIN,c.CONTINENT,bool(b.near.iloc[row]),bool(b.eligible.iloc[row])))
metrics=['fixes','individuals','near_fixes','near_individuals','close_steps','step_individuals','outside_domain','short_intervals','short_near_intervals']
parts=pd.DataFrame(by_study)
a=parts.groupby(['species','study'],as_index=False).agg({**{col:'sum' for col in metrics},'first_fix':'min','last_fix':'max'})
summary=a.groupby('species',as_index=False).agg({**{col:'sum' for col in metrics},'study':'nunique'}).rename(columns={'study':'studies'})
by_study=a.to_dict('records')
out=pd.DataFrame(summary).merge(traits,how='left',on='species')
out.sort_values('species').to_csv(output/'species.csv',index=False)
pd.DataFrame(by_study).to_csv(output/'species_studies.csv',index=False)
pd.DataFrame(region,columns=['species','study','country','continent','near','eligible']).drop_duplicates().to_csv(output/'land_evidence.csv',index=False)
print(len(files),'trajectory files;',len(out),'avian names;',out.fixes.sum(),'fixes',flush=True)

