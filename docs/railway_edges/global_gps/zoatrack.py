import requests,zipfile,json
from bs4 import BeautifulSoup
from pathlib import Path
import pandas as pd
w=Path('work/world_bird_gps')
u='https://api.datacite.org/dois';data=requests.get(u,params={'client-id':'ala.repo','query':'url:*zoatrack.org*','page[size]':100,'resource-type-id':'dataset'},timeout=30).json()['data']
for a in data:
 t=a['attributes']['titles'][0]['title']
 print(t)
 if not any(token in t.lower() for token in ['cassowar','falcon','royal albatross']):continue
 url=a['attributes']['url'].replace('http:','https:');p=w/'zoatrack'/(url.split('/')[-1]+'.zip')
 if not p.exists():
  z=requests.get(url+'.zip',timeout=30);z.raise_for_status();p.write_bytes(z.content)
 z=zipfile.ZipFile(p);ref=z.read('reference.txt').decode(errors='replace')
 print(ref[:650])
 if 'cassowar' in t.lower() or 'royal albatross' in t.lower():
  d=pd.read_csv(z.open('zoatrack-data.csv'));d=d[~d.DELETED].dropna(subset=['DATE','ANIMALID','LONGITUDE','LATITUDE'])
  out=pd.DataFrame(dict(lon=d.LONGITUDE,lat=d.LATITUDE,time=pd.to_datetime(d.DATE,utc=True),bird=d.ANIMALID.astype(str),species=('Casuarius casuarius' if 'cassowar' in t.lower() else 'Diomedea sanfordi'),study=t))
  out.to_parquet(w/'clean'/('AU-'+p.stem+'.parquet'),index=False)
