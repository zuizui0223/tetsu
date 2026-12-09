from pathlib import Path
import pandas as pd
w=Path('work/world_bird_gps')
d=pd.read_csv(w/'9601265/rsos190397_si_001.csv',skipinitialspace=True,encoding='latin1')
t=pd.to_datetime(d.Date+' '+d.Time,format='mixed',utc=True,errors='coerce')
ok=d.Latitude.between(-90,90)&d.Longitude.between(-180,180)&(d['Number Sats']>=4)&t.notna()&d.Individual.notna()
df=pd.DataFrame(dict(lon=d.Longitude,lat=d.Latitude,time=t,bird=d.Individual,species='Gallirallus australis',study='Weka GPS 10.6084/m9.figshare.9601265'))[ok]
df.to_parquet(w/'clean/NZ-weka.parquet',index=False)
print(len(d),len(df),df.bird.nunique())
