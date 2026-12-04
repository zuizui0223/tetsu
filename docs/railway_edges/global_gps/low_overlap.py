"""Identify cross-release low-HWI trajectories sharing five or more exact, distinct positions and times."""
import json
from pathlib import Path
from collections import defaultdict
import duckdb,pandas as pd

w=Path('work/world_bird_gps');out=Path('work/tetsu/docs/railway_edges/global_gps')
con=duckdb.connect()
con.execute("set threads=2;set memory_limit='850MB';set temp_directory='work/world_bird_gps/scratch_alias'")
con.from_parquet([str(f) for f in (w/'marked').glob('*.parquet')]).create_view('records')
traits=pd.read_csv(w/'traits.csv')
low=traits.loc[traits.hwi<21,['species','hwi']]
con.register('low',low)
con.execute("""create temp table rawlow as select distinct species,study,bird,time,lon,lat,near
from records semi join low using(species)""")
con.execute("""create temp table tracks as select species,study,bird,row_number() over(order by species,study,bird) id from (select distinct species,study,bird from rawlow)""")
con.execute("""create temp table fixes as select id,time,lon,lat,near from rawlow join tracks using(species,study,bird)""")
pairs=con.sql("""select x.id a,y.id b,count(distinct x.time) n,count(distinct (x.lon,x.lat)) positions
from fixes x join fixes y on x.time=y.time and x.lon=y.lon and x.lat=y.lat and x.id<y.id
join tracks tx on x.id=tx.id join tracks ty on y.id=ty.id
where tx.species=ty.species and tx.study<>ty.study
group by x.id,y.id having count(distinct x.time)>=5 and count(distinct (x.lon,x.lat))>=5""").df()
tracks=con.sql('select * from tracks').df();parent={int(i):int(i) for i in tracks.id}
def find(x):
 while parent[x]!=x:
  parent[x]=parent[parent[x]];x=parent[x]
 return x
for r in pairs.itertuples():
 a,b=find(r.a),find(r.b)
 if a!=b:parent[max(a,b)]=min(a,b)
groups=tracks[['id']].copy();groups['linked']=groups.id.map(find);con.register('groups',groups)
con.execute("""create temp table unified as select linked,time,min(lon) lon,min(lat) lat,bool_or(near) near
from fixes join groups using(id) group by linked,time having min(lon)=max(lon) and min(lat)=max(lat)""")
scores=con.sql("""with prev as (select *,lag(time) over w t0,lag(lon) over w x0,lag(lat) over w y0,lag(near) over w n0 from unified window w as (partition by linked order by time)),
step as (select *,epoch(time-t0) sec,12742000*asin(sqrt(least(1.0,pow(sin(radians(lat-y0)/2),2)+cos(radians(lat))*cos(radians(y0))*pow(sin(radians(lon-x0)/2),2)))) dist from prev),
class as (select *,coalesce(n0 and near and sec between 5 and 300 and dist between 50 and 1000 and dist/nullif(sec,0) between 3 and 35,false) eligible from step)
select t.species,count(*) fixes,count(distinct linked) linked_tracks,countif(near) near_fixes,count(distinct linked) filter(where near) near_tracks,countif(eligible) eligible_steps,count(distinct linked) filter(where eligible) eligible_tracks from class join tracks t on linked=t.id group by t.species order by t.species""").df()
scores.merge(low,on='species',how='left').to_csv(out/'low_hwi_linked_tracks.csv',index=False)
if len(pairs):
 pairs=pairs.merge(tracks.rename(columns={'id':'a','study':'study_a','bird':'bird_a'}),on='a').merge(tracks.rename(columns={'id':'b','study':'study_b','bird':'bird_b'}),on=['b','species'])
pairs.to_csv(w/'summary/low_hwi_overlap_pairs.csv',index=False)
print('cross-study matching pairs:',len(pairs));print(scores[scores.eligible_steps>0].to_string(index=False))
