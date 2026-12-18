"""Species contributions to the original matched French along-minus-across Jaccard.

Arguments: French panel directory, original AVONET workbook, Sheard workbook, output directory.
"""
import sys
import json
from pathlib import Path
from collections import defaultdict

import numpy as np
import pandas as pd
from check_hwi_transfer import taxa_sets

panel, avonet, sheard, dest = map(Path, sys.argv[1:])
wing_groups = taxa_sets(avonet)
traits = pd.read_excel(avonet,sheet_name='AVONET1_BirdLife').set_index('Species1')
territories = defaultdict(set)
source = pd.read_excel(sheard,sheet_name='speciesdata',keep_default_na=False)
for a,b,value in source[['Species name','IUCN name','Territoriality']].itertuples(index=False,name=None):
    for raw in [a,b]:
        if value in ('strong','weak','none'):
            territories[raw.replace('_',' ').strip().casefold()].add(value)

def weighted(frame):
    return frame.groupby(['cell','year']).mean().groupby('cell').mean().mean()

rows = []
for season in ['early','late']:
    prefix = 'fr_'+season
    visits = pd.read_pickle(panel/(prefix+'_panel.pkl')).set_index('eventID')
    archive = json.loads((panel/(prefix+'_cross_band_result.json')).read_bytes())['arms']['active']
    for rule, data in [('single_band',archive['all_points_single_band']),('endpoint',archive)]:
        sample = []
        for row in data['observations']:
            if row['diff'] is None:
                continue
            pairs = {}
            for direction in ('along','across'):
                a,b = [set(visits.at[i,'species']) for i in row['events'][direction]]
                pairs[direction] = [(a&b&g,(a|b)&g) for g in wing_groups]
                assert [[len(i),len(u)] for i,u in pairs[direction]]==row['counts'][direction]
            sample.append((tuple(row['cell']),row['year'],pairs,row['diff']))
        for group_index, group in enumerate(['low','high']):
            members = sorted(set.union(*(pairs[k][group_index][1] for _,_,pairs,_ in sample for k in pairs)))
            group_rows = []
            for species in members:
                entries = []
                for cell,year,pairs,baseline in sample:
                    factors = {}
                    removed = []
                    for key in ['along','across']:
                        shared, union = pairs[key][group_index]
                        factors[key] = (species in shared)/len(union)
                        denominator = len(union-{species})
                        removed.append(len(shared-{species})/denominator if denominator else np.nan)
                    # Only one wing group changes after deletion. Recompute its two denominators.
                    original = [len(pairs[k][group_index][0])/len(pairs[k][group_index][1]) for k in ['along','across']]
                    shift = removed[0]-removed[1]-(original[0]-original[1])
                    entries.append(dict(cell=cell,year=year,along=factors['along'],across=factors['across'],
                                        baseline=baseline,without=baseline+shift*(1 if group=='low' else -1)))
                frame = pd.DataFrame(entries)
                means = weighted(frame)
                common = frame.dropna(subset=['without'])
                revised = weighted(common)
                labels = territories[species.casefold()]
                trait = traits.loc[species]
                group_rows.append(dict(season=season,rule=rule,wing=group,species=species,hwi=trait['Hand-Wing.Index'],
                    habitat=trait.Habitat,migration=trait.Migration,territory=next(iter(labels)) if len(labels)==1 else 'unresolved',
                    n_sets=len(frame),cells=frame.cell.nunique(),along=means.along,across=means.across,
                    contribution=means.along-means.across,
                    cells_shared_along=frame.loc[frame.along>0,'cell'].nunique(),
                    cells_shared_across=frame.loc[frame.across>0,'cell'].nunique(),
                    omission_sets=len(common),omission_cells=common.cell.nunique(),without_species=revised.without,
                    baseline_same_sets=revised.baseline))
            assert np.isclose(sum(v['contribution'] for v in group_rows),data['summary'][group])
            rows.extend(group_rows)
pd.DataFrame(rows).to_csv(dest/'france_hwi_species_contributions.csv',index=False)
