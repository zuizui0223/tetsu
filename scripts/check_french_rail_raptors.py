"""Habitat and same-visit raptor detections at French active-line pair endpoints.

Arguments: directory containing French panels and rail pairs, AVONET CSV, output JSON.
"""
from pathlib import Path
import sys
import json
import pandas as pd
from scipy.stats import t

panel, avonet, output = map(Path,sys.argv[1:])
traits = pd.read_csv(avonet)
broad = set(traits.loc[traits.Order1.isin(['Accipitriformes','Falconiformes']) &
                       traits['Trophic.Niche'].eq('Vertivore'),'Species1'])
bird_hunters = {'Accipiter nisus','Accipiter gentilis','Falco peregrinus','Falco subbuteo','Falco columbarius'}
assert bird_hunters <= set(traits.Species1)
report = {}
for season in ['early','late']:
    prefix = 'fr_'+season
    visits = pd.read_pickle(panel/(prefix+'_panel.pkl')).set_index('eventID')
    records = {}
    for row in json.loads((panel/(prefix+'_rail_pairs.json')).read_bytes())['rows']:
        if row['status']!='active':
            continue
        for event,cover in zip(row['events'],row['cover']):
            habitat = 'crop' if cover[1]>.5 else 'tree' if cover[0]>.5 else 'other'
            seen = set(visits.at[event,'species'])
            fields = (tuple(row['cell']), row['year'],habitat,bool(seen&broad),bool(seen&bird_hunters))
            assert event not in records or fields==records[event]
            records[event] = fields
    frame = pd.DataFrame.from_records(list(records.values()), columns=['cell','year','habitat','broad','hunters'])
    counts = frame.groupby('habitat').agg(visits=('year','size'),broad=('broad','sum'),hunters=('hunters','sum'))
    results = {}
    for col in ['broad','hunters']:
        rates = frame.groupby(['cell','year','habitat'])[col].mean().unstack()
        diff = (rates.crop-rates.tree).dropna()
        bycell = diff.groupby(level='cell').mean()
        m = bycell.mean()
        h = t.ppf(.975,len(bycell)-1)*bycell.sem()
        results[col] = dict(cell_years=len(diff),cells=len(bycell),difference=m,ci95=[m-h,m+h])
    report[season] = dict(counts=counts.to_dict(orient='index'),crop_minus_tree=results)
output.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n',encoding='utf8')
