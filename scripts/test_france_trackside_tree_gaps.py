"""Test tree gaps beside SNCF alignments within previously matched French counts.

Args: workspace data directory (contains edge_band_hwi and forest_edge_hwi), output directory.
"""
import json
import sys
from pathlib import Path
from itertools import groupby
import numpy as np
import pandas as pd
from pyproj import Transformer
from shapely.geometry import Point
from scipy.stats import t
from hwi_directional_geometry import lines, nearest, tangent
from forest_edge_rail_pairs import query

src,dest=map(Path,sys.argv[1:])
work=src/'edge_band_hwi'
network=lines(src/'directional_hwi/sncf_2018.geojson',True)
proj=Transformer.from_crs(4326,2154,always_xy=True)
inv=Transformer.from_crs(2154,4326,always_xy=True)
species=['Erithacus rubecula','Parus major','Phylloscopus collybita']
runs={}
rows=[]
for season in ['early','late']:
    prefix='fr_'+season
    panel=pd.read_pickle(work/(prefix+'_panel.pkl')).set_index('eventID')
    arms=json.loads((work/(prefix+'_cross_band_result.json')).read_bytes())['arms']['active']
    for rule,arm in [('endpoint',arms),('single_band',arms['all_points_single_band'])]:
        for row in arm['observations']:
            if row['diff'] is None:
                continue
            along=row['geometry']['along']
            pts=[Point(*proj.transform(*xy)) for xy in along['xy']]
            k=nearest(pts[0],network)
            assert k is not None and k==nearest(pts[1],network) and network[1][k]==(along['route'],'active')
            line=network[0][k]
            stations=[line.project(p) for p in pts]
            lo,hi=sorted(stations)
            length=hi-lo
            cache_key=(row['year'],k,round(lo,4),round(hi,4))
            if cache_key not in runs:
                v=tangent(line,stations[0])
                offset=np.array(pts[0].coords[0])-line.interpolate(stations[0]).coords[0]
                sign=np.sign(v[0]*offset[1]-v[1]*offset[0])
                n=int(np.ceil(length/10))
                pixels=[]
                for pos in lo+(np.arange(n)+.5)*length/n:
                    vec=tangent(line,pos)
                    normal=sign*np.array([-vec[1],vec[0]])
                    center=np.array(line.interpolate(pos).coords[0])
                    pixels.append([(row['year'],*inv.transform(*(center+normal*d))) for d in [10,20,30]])
                runs[cache_key]=(length/n,pixels)
            shared={}
            for direction,events in row['events'].items():
                a,b=[set(panel.at[i,'species']) for i in events]
                shared[direction]=np.array([int(sp in a&b) for sp in species])
            vals=shared['along']-shared['across']
            tree=lambda direction: np.asarray(row['geometry'][direction]['cover'])[:,0]
            rows.append(dict(season=season,rule=rule,cell=str(row['cell']),year=row['year'],route=along['route'],
                             run=cache_key,length=length,along_tree=tree('along').mean(),
                             across_tree=tree('across').mean(),endpoint_gap=np.ptp(tree('along')),
                             shared_along=shared['along'].mean(),advantage=vals.mean(),**dict(zip(species,vals))))
request={q for _,pixels in runs.values() for transect in pixels for q in transect}
print(len(request),'survey-year pixels requested',flush=True)
values,tags=query(request,src/'forest_edge_hwi',src,memory_only=True)
gaps={}
for key,(step,pixels) in runs.items():
    v=np.array([[values[p] for p in transect] for transect in pixels])
    valid=np.isin(v,[1,2,4,5,7,8,9,11]).all()
    gaps[key]=step*max((sum(1 for _ in g) for is_gap,g in groupby((v!=2).all(axis=1)) if is_gap),default=0) if valid else np.nan
df=pd.DataFrame(rows)
df['longest_gap_m']=df.run.map(gaps)
df.drop(columns='run').to_csv(dest/'france_trackside_tree_gap_sets.csv',index=False)

def fit(d):
    # Within-cell comparison. Geometric length and endpoint tree cover held fixed.
    cols=['longest_gap_m','length','along_tree','across_tree','endpoint_gap','shared_along','advantage',*species]
    m=d[cols]-d.groupby('cell')[cols].transform('mean')
    m=m.div(np.sqrt(d.groupby('cell').year.transform('size')),axis=0)
    x=m.iloc[:,:5].to_numpy().copy()
    x[:,:2]/=100
    # Some endpoint differences are identically zero after centring. Only
    # identifiability of the target slope requires an independent column.
    gap=x[:,0]
    nuisance=x[:,1:]
    residual=gap-nuisance@np.linalg.lstsq(nuisance,gap,rcond=1e-10)[0]
    if np.linalg.norm(residual)<1e-8 or len(d)-d.cell.nunique()<=np.linalg.matrix_rank(x):
        return None
    return residual@m.iloc[:,5:].to_numpy()/(residual@residual)
result={}
for (season,rule),frame in df.groupby(['season','rule']):
    d=frame.dropna(subset=['longest_gap_m'])
    counts=d.groupby('cell').size()
    slope=fit(d)
    info=dict(sets=len(frame),valid=len(d),cells=len(counts),replicated_cells=int(sum(counts>1)),
              gap_m_quartiles=d.longest_gap_m.quantile([.25,.5,.75]).tolist())
    if slope is not None:
        om=[fit(d[d.cell!=c]) for c in counts[counts>1].index]
        info['per_100m'] = dict(zip(['shared_along','advantage',*species],slope))
        if len(om)>=3 and all(v is not None for v in om):
            om=np.array(om)
            half=t.ppf(.975,len(om)-1)*om.std(axis=0)*np.sqrt(len(om)-1)
            info['ci95']={k:[v-h,v+h] for (k,v),h in zip(info['per_100m'].items(),half)}
    result[season+'_'+rule]=info
(dest/'france_trackside_tree_gap_results.json').write_text(json.dumps(dict(results=result,tiles=tags),indent=2,allow_nan=False)+'\n',encoding='utf8')
