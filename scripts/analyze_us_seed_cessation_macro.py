"""US legal completions in a national matched panel of existing 200-km rail landscapes."""
import argparse
from collections import defaultdict
from datetime import datetime
import json
import re
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
import shapefile
from pyproj import Transformer,Geod
from scipy.optimize import linear_sum_assignment
from scipy.stats import hypergeom,t
from shapely.geometry import shape,Point
from analyze_seasonal_rail_resources import ACTIVE

FWD=Transformer.from_crs(4326,6933,always_xy=True)
INV=Transformer.from_crs(6933,4326,always_xy=True)
GEOD=Geod(ellps="WGS84")


def center(c):
    return INV.transform((c[0]+.5)*200000-17400000,(c[1]+.5)*200000-7400000)


def footprints(features):
    dates=defaultdict(list)
    for f in features:
        attr=f['attributes']
        # Count all mapped alignments, including undated cases, for comparator exclusion.
        cells=set()
        for path in f['geometry']['paths']:
            for lo,la in path:
                x,y=FWD.transform(lo,la)
                cells.add((int((x+17400000)//200000),int((y+7400000)//200000)))
        date=pd.to_datetime(attr["Completed"],format="%m/%d/%Y",errors="coerce")
        approved=pd.to_datetime(attr["Approved"],format="%m/%d/%Y",errors="coerce")
        filed=pd.to_datetime(attr["Filed"],format="%m/%d/%Y",errors="coerce")
        year_match=re.search(r"(19[0-9]{2}|20[0-9]{2})$",str(attr["Completed"]).strip())
        year=int(year_match.group(1)) if year_match else None
        if year and any(pd.notna(q) and (q.year>year or (pd.notna(date) and q>date)) for q in (approved,filed)):
            year=None
        for c in cells:
            dates[c].append((attr['Docket'],year))
    return dates


def design(args):
    with ZipFile(args.frame) as z:
        rows=json.loads(z.read(z.namelist()[0]))["years"]["2023"]
    with ZipFile(args.countries) as z:
        base=next(k[:-4] for k in z.namelist() if k.endswith('.shp'))
        reader=shapefile.Reader(shp=z.open(base+'.shp'),shx=z.open(base+'.shx'),dbf=z.open(base+'.dbf'),encoding='latin1')
        us=next(shape(s.shape.__geo_interface__) for s in reader.iterShapeRecords() if s.record.as_dict()['ADMIN']=='United States of America')
    contexts=defaultdict(list)
    for r in rows:
        if r['continent']!='North America' or not r[ACTIVE]:
            continue
        for k in ('a','b'):
            c=tuple(r[k]);lon,lat=center(c)
            if -125<lon<-65 and 24<lat<50 and us.covers(Point(lon,lat)):
                contexts[c].append([r['mean_tree_consensus_fullcell'],r['mean_log_population_density'],r['mean_log_road_density']])
    docs=json.loads(args.stb.read_bytes())
    dates=footprints(docs['features'])
    cases={}
    for c in contexts:
        records=set(dates.get(c,[]))
        years={year for _,year in records}
        if None in years:
            continue
        eligible=[yr for yr in years if 2014<=yr<=2020 and not any(yr-2<=v<=yr+4 and v!=yr for v in years)]
        if eligible:
            yr=min(eligible)
            cases[c]=(tuple(sorted(d for d,v in records if v==yr)),yr)
    # Exclude shared dockets rather than treating the same case as two independent events.
    duplicates={d for d in {d for ds,_ in cases.values() for d in ds} if sum(d in ds for ds,_ in cases.values())>1}
    cases={c:v for c,v in cases.items() if not (set(v[0]) & duplicates)}
    controls=sorted(set(contexts)-set(cases))
    casecells=sorted(cases)
    avg={c:np.mean(v,axis=0) for c,v in contexts.items()}
    sd=np.std(list(avg.values()),axis=0)
    cost=np.full((len(cases),len(controls)+len(cases)),1e5)
    distances={}
    for i,c in enumerate(casecells):
        for j,k in enumerate(controls):
            km=GEOD.inv(*center(c),*center(k))[2]/1000
            distances[c,k]=km
            yr=cases[c][1]
            clean=all(v is not None and not yr-2<=v<=yr+4 for _,v in dates.get(k,[]))
            if km<=550 and clean:
                cost[i,j]=km/200+np.linalg.norm((avg[c]-avg[k])/sd)
        cost[i,len(controls)+i]=1000
    ii,jj=linear_sum_assignment(cost)
    pairs=[(casecells[i],controls[j],*cases[casecells[i]],distances[casecells[i],controls[j]]) for i,j in zip(ii,jj) if cost[i,j]<1000]
    return pairs,dict(features=len(docs['features']),active_frame_cells=len(contexts),eligible_case_cells=len(cases),control_cells=len(controls))


def main(args):
    pairs,support=design(args)
    raw=pd.read_csv(args.work/'global_annual_counts.csv.gz')
    links=set(pd.read_csv(args.work/'global_links.csv').plant)
    mode=pd.read_csv(args.work/'global_modes.csv').groupby('sp')['mode'].agg(frozenset)
    wind=set(mode[mode.map(lambda s:s=={'wind'})].index)-links
    with ZipFile(args.work/'global_trees.zip') as z:
        td=pd.read_csv(z.open('taxon.txt'),sep='\t')
    td=td[(td.taxonRank=='species')&(td.taxonomicStatus=='accepted')]
    trees=set(td.genus+' '+td.specificEpithet)
    raw=raw[raw.species.isin(trees&(links|wind))]
    bycell={c:v for c,v in raw.groupby('cell')}
    measurements=[]
    for c,k,docket,yr,km in pairs:
        counts=[]
        for site in (c,k):
            rec=bycell.get(100*site[0]+site[1],raw.iloc[:0])
            for yy in ([yr-2,yr-1],[yr+1,yr+2],[yr+3,yr+4]):
                counts.append(rec[rec.year.isin(yy)].groupby('species').records.sum())
        counts=pd.concat(counts,axis=1).fillna(0)
        totals=counts.sum().to_numpy()
        draw=int(min(totals))
        record=dict(case=c,control=k,docket=docket,year=yr,distance_km=km,depth=draw)
        if draw>=20:
            p=hypergeom.sf(0,totals,counts.to_numpy(),draw)
            for g,names in [('bird',links),('wind',wind)]:
                use=counts.index.isin(names)
                if use.sum()<3:
                    break
                a,b,x,d,e,f=p[use].T
                record[g]=float(np.mean((1-a)*b*x-(1-d)*e*f))
            if all(g in record for g in ('bird','wind')):
                record['difference']=record['bird']-record['wind']
        measurements.append(record)
    values=[r['difference'] for r in measurements if 'difference' in r]
    result=dict(support=support,pairs=measurements,eligible=len(values),mean=float(np.mean(values)) if values else None,
                positive=sum(v>0 for v in values),negative=sum(v<0 for v in values))
    # Distinct cells and dockets still can share regional conditions. No nominal event-level CI.
    args.out.write_text(json.dumps(result,indent=2,allow_nan=False),encoding='utf8')


if __name__=='__main__':
    p=argparse.ArgumentParser()
    for name in ('work','frame','stb','countries','out'):
        p.add_argument(name,type=Path)
    main(p.parse_args())
