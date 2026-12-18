from pathlib import Path
import duckdb,pandas as pd
w=Path('work/world_bird_gps')
o=Path('work/tetsu/docs/railway_edges/global_gps')
traits=pd.read_csv(w/'traits.csv'); low=traits[traits.hwi<21][['species','hwi']]
c=duckdb.connect();c.execute("set threads=2");c.register('low',low)
d=c.sql("""select filename,species,study,hwi,count(*) source_fixes,countif(near) near_source_fixes,count(distinct bird) labels
from read_parquet('work/world_bird_gps/marked/*.parquet',filename=true) join low using(species) group by all""").df()
f=pd.read_csv(o/'file_inventory.csv').set_index('uuid')
d['source']=d.filename.map(lambda s:Path(s).stem)
d['doi']=d.source.map(f.doi)
d.loc[d.source.str.startswith('CM-'),'doi']='10.6084/m9.figshare.25857385.v1'
d.loc[d.source.eq('NZ-weka'),'doi']='10.6084/m9.figshare.9601265'
for i,row in d[d.source.str.startswith('AU-')].iterrows():
 d.loc[i,'doi']='10.4226/68/5701f934048ee' if 'juvenile' in row.study.lower() else '10.4226/68/5701f94bed1c8'
d.drop(columns=['filename']).sort_values(['species','study','source']).to_csv(o/'low_hwi_sources.csv',index=False)
print(d[d.near_source_fixes.gt(0)][['species','study','doi']].drop_duplicates().to_string(index=False))
