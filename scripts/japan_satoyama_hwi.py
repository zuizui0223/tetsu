"""Arguments: Satoyama zip, N05-24 zip, AVONET csv, output directory."""
import sys
from pathlib import Path
from zipfile import ZipFile
import geopandas as gpd
import numpy as np
import pandas as pd
from pyproj import Transformer
from shapely.geometry import LineString

birds, rails, traits, dest = map(Path, sys.argv[1:])
with ZipFile(birds) as z:
    data = pd.read_csv(z.open('occurrence.txt'), sep='\t', usecols=['year','month','day','decimalLatitude','decimalLongitude','verbatimLocality','scientificName'])
data = data[data.month.isin([4,5])].copy()
av = pd.read_csv(traits).dropna(subset=['Hand-Wing.Index'])
guilds = [set(av.loc[mask,'Species1']) for mask in (av['Hand-Wing.Index']<21,av['Hand-Wing.Index']>=21)]
x,y = Transformer.from_crs(4326,6933,always_xy=True).transform(data.decimalLongitude,data.decimalLatitude)
data['x'] = ((x+17400000)//200000).astype(int)
data['y'] = ((y+7400000)//200000).astype(int)
data['date'] = pd.to_datetime(data[['year','month','day']])
assert data.verbatimLocality.notna().all()
visits = data.groupby(['year','x','y','date','verbatimLocality']).scientificName.agg(set)
cells = {k:list(zip(v.index.get_level_values('date'),v)) for k,v in visits.groupby(level=['year','x','y'])}
rail = gpd.read_file('/vsizip/'+rails.resolve().as_posix()+'/UTF-8/N05-24_RailroadSection2.shp',encoding='utf-8').to_crs(6933)
rail['start'] = rail.N05_005b.astype(int)
rail['end'] = rail.N05_005e.astype(int)
rail['last'] = rail.groupby('N05_006').end.transform('max')
rows = []
for (yr,x,y), left in sorted(cells.items()):
    for dx,dy in [(1,0),(0,1)]:
        scores = []
        for da,a in left:
            for db,b in cells.get((yr,x+dx,y+dy),[]):
                unions = [(a|b)&g for g in guilds]
                if abs((da-db).days)<=7 and all(unions):
                    scores.append([len((a&b)&g)/len(u) for g,u in zip(guilds,unions)])
        if not scores:
            continue
        x0,y0 = (x+dx)*200000-17400000,(y+dy)*200000-7400000
        edge = LineString([(x0,y0),(x0+dy*200000,y0+dx*200000)])
        r = rail[rail.geometry.crosses(edge)]
        active = r[(r.start!=999)&(r.start<=yr)&(r.end>=yr)]
        ended = r[(r.end==r['last'])&(r.end!=999)&(r.end<yr)]
        low,high = np.mean(scores,axis=0)
        rows.append((x,y,x+dx,y+dy,yr,len(scores),active.N05_006.nunique(),ended.N05_006.nunique(),low,high,low-high))
cols = ['x1','y1','x2','y2','year','site_day_pairs','current_ids','ended_ids','low','high','difference']
pairs = pd.DataFrame(rows,columns=cols)
pairs.to_csv(dest/'japan_satoyama_hwi_boundaries.csv',index=False)
by_edge = pairs.groupby(cols[:4])[cols[6:]].mean()
def slopes(frame):
    X = np.column_stack((np.ones(len(frame)),np.log2(1+frame[['current_ids','ended_ids']])))
    assert np.linalg.matrix_rank(X)==3
    return np.linalg.lstsq(X,frame[['low','high','difference']],rcond=None)[0][1:]
ends = [(t[:2],t[2:]) for t in by_edge.index]
def contrast(frame, omission):
    current, ended = slopes(frame)
    delta = current-ended
    assert np.isclose(delta[0]-delta[1],delta[2])
    return dict(omitted_cell=omission,boundaries=len(frame),current_minus_ended_low=delta[0],
                current_minus_ended_high=delta[1],current_minus_ended_low_minus_high=delta[2])
comparisons = [contrast(by_edge,'none')]
for c in sorted(set(c for e in ends for c in e)):
    comparisons.append(contrast(by_edge.loc[[c not in e for e in ends]], f'{c[0]},{c[1]}'))
pd.DataFrame(comparisons).to_csv(dest/'japan_satoyama_direct_contrast.csv',index=False)
print(comparisons[0])
print(by_edge.groupby(by_edge.ended_ids>0)[['low','high','difference']].agg(['mean','size']))
