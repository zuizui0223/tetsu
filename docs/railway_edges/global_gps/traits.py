from pathlib import Path
import pandas as pd
w=Path('work/world_bird_gps')
f=pd.ExcelFile('work/bbs_replication/avonet_official.xlsx')
tables=[]
for i,s in enumerate(['AVONET1_BirdLife','AVONET2_eBird','AVONET3_BirdTree'],1):
 d=f.parse(s).rename(columns={f'Species{i}':'species','Hand-Wing.Index':'hwi'})
 d['taxonomy']=s
 tables.append(d[['species','hwi','Habitat','taxonomy']])
pd.concat(tables).drop_duplicates('species').to_csv(w/'traits.csv',index=False)
