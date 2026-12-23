"""Rescore fixed French directional matches. Args: panel directory, Sheard xlsx, AVONET xlsx, output json."""
from collections import defaultdict
import hashlib
import json
from pathlib import Path
import sys

import pandas as pd
from scipy.stats import t
from check_hwi_transfer import taxa_sets

panel, workbook, avonet, output = map(Path, sys.argv[1:])
raw = workbook.read_bytes()
assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()=='50c244a773a5ba26193b3eb2e3d3495e32282111'
territories = defaultdict(set)
species = pd.read_excel(workbook, sheet_name='speciesdata',keep_default_na=False)
for first, second, label in species[['Species name','IUCN name','Territoriality']].itertuples(index=False,name=None):
    label = label.lower().strip()
    if label in {'strong','weak','none'}:
        for alias in [first,second]:
            territories[' '.join(alias.replace('_',' ').split()).casefold()].add(label=='strong')
low, high = taxa_sets(avonet)
groups = [set(sp for sp in wing if territories[sp.casefold()]=={strong})
          for wing in [low,high] for strong in [True,False]]

def summarize(rows):
    if not rows:
        return {'sets':0,'cells':0}
    frame = pd.DataFrame(rows)
    cells = frame.groupby(['cell','year']).mean().groupby('cell').mean()
    result = {'sets':len(rows),'cells':len(cells)}
    for label,values in cells.items():
        mean = values.mean()
        result[label] = {'mean':mean}
        if len(values)>=5:
            delta = t.ppf(.975,len(values)-1)*values.sem()
            result[label]['ci95'] = [mean-delta,mean+delta]
    return result

report = {}
for season in ['early','late']:
    prefix = 'fr_'+season
    visits = pd.read_pickle(panel/(prefix+'_panel.pkl')).set_index('eventID')
    assert visits.index.is_unique
    source = json.loads((panel/(prefix+'_cross_band_result.json')).read_bytes())['arms']['active']
    for rule, archive in [('single_band',source['all_points_single_band']),('endpoint',source)]:
        within, interaction, replay, without_strong, same_sets = [],[],[],[],[]
        observed = set()
        for row in archive['observations']:
            js = []
            for direction in ['along','across']:
                a,b = [set(visits.at[key,'species']) for key in row['events'][direction]]
                observed.update(a|b)
                counts = [[len((a&b)&g),len((a|b)&g)] for g in [low,high,*groups]]
                assert counts[:2]==row['counts'][direction]
                js.append([n/d if d else None for n,d in counts])
            diffs = [a-b if None not in (a,b) else None for a,b in zip(*js)]
            l,h,ls,lw,hs,hw = diffs
            key = dict(cell=tuple(row['cell']),year=row['year'])
            if None not in (l,h):
                replay.append(dict(**key,d=l-h))
            if None not in (lw,hw):
                without_strong.append(dict(**key,d=lw-hw))
                same_sets.append(dict(**key,d=l-h))
            if None not in (ls,lw):
                within.append(dict(**key,strong=ls,other=lw,strong_minus_other=ls-lw))
                if None not in (hs,hw):
                    interaction.append(dict(**key,interaction=(ls-lw)-(hs-hw)))
        check = summarize(replay)
        assert abs(check['d']['mean']-archive['summary']['diff'])<1e-10
        report[prefix+'_'+rule] = dict(selected=len(archive['observations']),baseline=check,
            species_by_group=[len(observed&g) for g in groups],
            low_strong_species=sorted(observed&groups[0]),
            non_year_round_hwi=summarize(without_strong),baseline_on_these_sets=summarize(same_sets),
            hwi_species_without_territoriality=len(((low|high)&observed)-set.union(*groups)),
            within_low=summarize(within),four_groups=summarize(interaction))
output.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n',encoding='utf8')
