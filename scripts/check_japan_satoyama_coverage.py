"""Audit national survey coverage. Arguments: Satoyama DwCA, N05-24 zip, output directory."""
from pathlib import Path
import sys
from zipfile import ZipFile

import geopandas as gpd
import pandas as pd
from pyproj import Transformer
from shapely.geometry import LineString

birds, rails, dest = map(Path, sys.argv[1:])
fields = ['year', 'decimalLatitude', 'decimalLongitude', 'scientificName',
          'eventID', 'samplingEffort', 'samplingProtocol']
with ZipFile(birds) as archive:
    records = pd.read_csv(archive.open('occurrence.txt'), sep='\t', usecols=fields)
xy = Transformer.from_crs(4326, 6933, always_xy=True)
x, y = xy.transform(records.decimalLongitude, records.decimalLatitude)
records['cell_x'] = ((x + 17400000) // 200000).astype(int)
records['cell_y'] = ((y + 7400000) // 200000).astype(int)
coverage = records.groupby(['cell_x', 'cell_y', 'year']).agg(
    occurrence_rows=('year', 'size'), scientific_names=('scientificName', 'nunique')).reset_index()
coverage.to_csv(dest / 'japan_satoyama_grid_coverage.csv', index=False)
rail = gpd.read_file('/vsizip/' + rails.resolve().as_posix() +
                     '/UTF-8/N05-24_RailroadSection2.shp', encoding='utf-8').to_crs(6933)
bounds = []
for year, sites in coverage.groupby('year'):
    active = rail[(rail.N05_005b.astype(int) <= year) & (rail.N05_005e.astype(int) >= year)]
    cells = set(zip(sites.cell_x, sites.cell_y))
    for i, j in sorted(cells):
        for di, dj in [(1, 0), (0, 1)]:
            if (i + di, j + dj) not in cells:
                continue
            x0 = (i + di) * 200000 - 17400000
            y0 = (j + dj) * 200000 - 7400000
            edge = LineString([(x0, y0), (x0 + dj * 200000, y0 + di * 200000)])
            crossed = any(active.geometry.crosses(edge))
            bounds.append((year, i, j, i + di, j + dj, crossed))
pairs = pd.DataFrame(bounds, columns=['year','x1','y1','x2','y2','active_geometry_crosses'])
pairs.to_csv(dest / 'japan_satoyama_boundary_coverage.csv', index=False)
print(len(records), records[['samplingEffort','samplingProtocol','eventID']].count().to_dict())
print(len(pairs), len(pairs.drop_duplicates(['x1','y1','x2','y2'])), int(pairs.active_geometry_crosses.sum()),
      len(pairs[pairs.active_geometry_crosses].drop_duplicates(['x1','y1','x2','y2'])))
