"""Screen May recorder placements against the rail map before using species lists.

Arguments: Fukushima archive, N05-24 archive, output CSV.
"""
import sys
from itertools import combinations
from pathlib import Path
from zipfile import ZipFile
import geopandas as gpd
import pandas as pd

birds, rails, output = map(Path, sys.argv[1:])
with ZipFile(birds) as archive:
    events = pd.read_csv(archive.open('event.txt'),sep='\t')
rail = gpd.read_file('/vsizip/'+rails.resolve().as_posix()+'/UTF-8/N05-24_RailroadSection2.shp',
                     encoding='utf-8')
start,end = rail.N05_005b.astype(int),rail.N05_005e.astype(int)
last = end.groupby(rail.N05_006).transform('max')
rail = rail.cx[139.9:141.6,36.5:38.3].to_crs(32654)
rows = []
for year, visits in events[events.month==5].groupby('year'):
    coords = visits[['decimalLongitude','decimalLatitude']].drop_duplicates()
    points = gpd.GeoSeries(gpd.points_from_xy(coords.decimalLongitude,coords.decimalLatitude),crs=4326).to_crs(32654)
    for kind, mask in [('current',(start!=999)&(start<=year)&(end>=year)),
                       ('ended',(end==last)&(end!=999)&(end<year))]:
        geom = rail.geometry[mask.loc[rail.index]].unary_union
        near = [p for p in points if 15 <= p.distance(geom) <= 1000]
        eligible = sum(300 <= a.distance(b) <= 2000 for a,b in combinations(near,2))
        rows.append((year,kind,len(visits),len(points),len(near),eligible))
result = pd.DataFrame(rows,columns=['year','map_class','events','positions','positions_15_1000m','pairs_300_2000m'])
result.to_csv(output,index=False)
print(result.to_string(index=False))
