"""Summarize observed positions and the 100% observed convex hull versus the global rail layer."""
from pathlib import Path
import sys
import pandas as pd
import shapely
from pyproj import Transformer
sys.path.insert(0,str(Path('work/world_bird_gps').resolve()))
from annotate import index,tile
import numpy as np
w=Path('work/focal_non_gps')
groups=[]
for f in (w/'Great tit data 2016/Coordinate data').glob('*.csv'):
 d=pd.read_csv(f)
 for sex in ['male','female']:
  pts=d[['time',sex+'.X',sex+'.Y']].dropna().copy()
  pts.columns=['time','x','y'];groups.append(('Parus major',f.stem.split('_')[0]+'_'+sex,32631,pts))
d=pd.read_excel(next(w.glob('*s002.xlsx')),sheet_name='Breeding')
for k,g in d[d.Species.eq('Chiffchaff')].groupby('NameInStudy'):
 assert set(g['UTM Zone'])=={'32V'}
 pts=pd.DataFrame(dict(time=g.Date.astype(str)+' '+g.Time.astype(str),x=g.Easting,y=g.Northing)).dropna()
 groups.append(('Phylloscopus collybita',k,32632,pts))
rows=[]
for species,label,epsg,pts in groups:
 lon,lat=Transformer.from_crs(epsg,4326,always_xy=True).transform(pts.x,pts.y)
 tiles=np.unique(tile(lon,lat));assert len(tiles)==1
 tree,tr=index(int(tiles[0]));x,y=tr.transform(lon,lat);pos=shapely.points(x,y)
 ds=shapely.distance(pos,tree.geometries[tree.nearest(pos)])
 hull=shapely.convex_hull(shapely.multipoints(pos))
 dist=hull.distance(tree.geometries[tree.nearest(hull)])
 rows.append(dict(species=species,track=label,positions=len(pos),distinct_xy=pts[['x','y']].drop_duplicates().shape[0],days=pd.to_datetime(pts.time).dt.date.nunique(),min_fix_m=min(ds),min_hull_m=dist,fixes_within_250m=sum(ds<=250)))
res=pd.DataFrame(rows);res.to_csv(w/'overlap.csv',index=False);print(res.groupby('species').agg(ind=('track','size'),positions=('positions','sum'),min_fix=('min_fix_m','min'),min_hull=('min_hull_m','min'),max_hull=('min_hull_m','max'),near=('fixes_within_250m','sum')).to_string())
