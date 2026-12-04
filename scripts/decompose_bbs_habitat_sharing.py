"""Partition the archived BBS crossing contrast by AVONET habitat on its fixed support."""
import json
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from analyze_bbs_rail_validation import DOCS, CONTEXT, CROSS, joined, complete, read, presence, associations

av = pd.read_csv(Path(sys.argv[1])).set_index('Species1')
d = complete(joined()[0],['bbs_difference'])
cells = {(tuple(r['cell']),r['year']):presence(r) for r in read('bbs_cell_incidences.json.gz')['rows']}
wood = set(av.index[av.Habitat.isin(['Forest','Woodland'])])
targets = []
for wing in ['low','high']:
    parts = []
    for row in d.itertuples():
        a,b = [cells[c,row.year][wing] for c in row.edge]
        assert (set(a)|set(b)) <= set(av.index)
        overlap = {sp:a[sp]*b[sp] for sp in a.keys() & b.keys()}
        union = sum(a.values())+sum(b.values())-sum(overlap.values())
        w = sum(v for sp,v in overlap.items() if sp in wood)/union
        other = sum(v for sp,v in overlap.items() if sp not in wood)/union
        assert np.isclose(w+other,getattr(row,'bbs_'+wing))
        parts.append((w,other))
    columns = [wing+'_wood',wing+'_other']
    d[columns] = parts
    targets.extend(columns)
for group in ['wood','other']:
    d[group+'_difference'] = d['low_'+group]-d['high_'+group]
    targets.append(group+'_difference')
d['habitat_difference_of_contributions'] = d.wood_difference-d.other_difference
targets.extend(['habitat_difference_of_contributions','bbs_difference'])
est = associations(d,CONTEXT,CROSS,targets,lambda coefs:(coefs[0]-coefs[1])[None,:])
v = {k:est[k][0] for k in targets}
assert np.isclose(v['wood_difference']['estimate']+v['other_difference']['estimate'],v['bbs_difference']['estimate'])
r = dict(boundaries=d.edge.nunique(),years=sorted(map(int,d.year.unique())),informative_blocks=est['informative_blocks'],results=v)
(DOCS/'bbs_hwi_habitat_contributions.json').write_text(json.dumps(r,indent=2)+'\n',encoding='utf8')
print(json.dumps(r))
