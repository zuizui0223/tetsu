"""Count published woody plant taxa in the frozen HWI geography, pooling 2023–25."""
import argparse
import csv
import gzip
import json
from collections import Counter
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.csv as ac
from pyproj import Transformer


def main(work, source, frame, worldwide=False,historical=False):
    if worldwide:
        names=set(pd.read_csv(work/"global_links.csv").plant)
        modes=pd.read_csv(work/"global_modes.csv")
        names.update(modes.loc[modes["mode"].eq("wind"),"sp"])
    else:
        db=pd.read_csv(work/'eudis.csv',sep=';')
        db['species']=db.Species_POWO.str.extract(r'^([A-Z][a-z-]+ [a-z][a-z-]+)\b')[0]
        db=db.loc[db.Tree_or_Shrub.eq(1)].dropna(subset=['species'])
        names=set(db.species)
    tax=pd.read_csv(source/'taxa.csv.gz',sep='\t',quoting=csv.QUOTE_NONE,low_memory=False)
    plants=tax.loc[tax.active & tax.ancestry.fillna('').str.contains(r'(?:^|/)47126(?:/|$)')]
    spp=plants.loc[plants['rank'].eq('species') & plants.name.isin(names)]
    mapping=dict(zip(spp.taxon_id,spp.name))
    ids=set(mapping)
    for r in plants.loc[plants['rank'].isin(['subspecies','variety','form'])].itertuples():
        parent=next((int(k) for k in reversed(r.ancestry.split('/')) if int(k) in ids),None)
        if parent is not None:
            mapping[r.taxon_id]=mapping[parent]
    with ZipFile(frame) as z:
        rows=json.loads(z.read(z.namelist()[0]))['years']['2023']
    cells={100*r[k][0]+r[k][1] for r in rows for k in ('a','b')}
    crs=Transformer.from_crs(4326,6933,always_xy=True)
    cols=['latitude','longitude','positional_accuracy','taxon_id','quality_grade','observed_on']
    counts=Counter()
    years=pa.array([str(i) for i in range(2012,2025)] if historical else ["2023","2024","2025"])
    with gzip.open(source/'observations.csv.gz','rb') as f:
        reader=ac.open_csv(f,read_options=ac.ReadOptions(block_size=16*1024**2),
            parse_options=ac.ParseOptions(delimiter='\t',quote_char=False),
            convert_options=ac.ConvertOptions(include_columns=cols,column_types={k:pa.string() for k in cols}))
        wanted=pa.array(list(map(str,mapping)))
        for b in reader:
            mask=pc.and_(pc.equal(b['quality_grade'],'research'),pc.is_in(b['taxon_id'],value_set=wanted))
            mask=pc.and_(mask,pc.is_in(pc.utf8_slice_codeunits(b['observed_on'],0,4),value_set=years))
            d=b.filter(mask).to_pandas()
            if d.empty:
                continue
            for k in cols[:4]:
                d[k]=pd.to_numeric(d[k],errors='coerce')
            d=d[d.latitude.between(-90,90)&d.longitude.between(-180,180)&d.positional_accuracy.between(0,1000)]
            x,y=crs.transform(d.longitude.to_numpy(),d.latitude.to_numpy())
            d['cell']=(np.floor((x+17400000)/200000)*100+np.floor((y+7400000)/200000)).astype(int)
            d['species']=d.taxon_id.map(mapping)
            if historical:
                d["year"]=d.observed_on.str[:4].astype(int)
            keys=["cell","species","year"] if historical else ["cell","species"]
            counts.update(d[d.cell.isin(cells)].groupby(keys).size().to_dict())
    filename="global_annual_counts.csv.gz" if historical else ("global_counts.csv.gz" if worldwide else "woody_counts.csv.gz")
    pd.DataFrame([(*k,v) for k,v in sorted(counts.items())],columns=[*keys,"records"]).to_csv(work/filename,index=False)
    print(len(spp),sum(counts.values()),len(counts),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ('work','source','frame'):
        p.add_argument(k,type=Path)
    p.add_argument("--worldwide",action="store_true")
    p.add_argument("--historical",action="store_true")
    a=p.parse_args()
    main(a.work,a.source,a.frame,a.worldwide,a.historical)
