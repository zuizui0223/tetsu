from pathlib import Path
import pandas as pd
from pyproj import Transformer
w=Path('work/world_bird_gps')
tr=Transformer.from_crs(32633,4326,always_xy=True)
for tag,sp in [('black.casqued','Ceratogymna atrata'),('white.thighed','Bycanistes albotibialis')]:
 d=pd.read_csv(w/'cameroon'/(tag+'.csv'));frames=[]
 for i in [1,2]:
  x,y=tr.transform(d[f'x{i}_'],d[f'y{i}_'])
  frames.append(pd.DataFrame(dict(lon=x,lat=y,time=pd.to_datetime(d[f't{i}_'],utc=True),bird=d.ID.astype(str),species=sp,study='Hornbill e-obs Cameroon (Figshare used steps)')))
 f=pd.concat(frames).drop_duplicates();f.to_parquet(w/'clean'/('CM-'+tag+'.parquet'),index=False)
 print(sp,len(d),len(f),f.bird.nunique())
