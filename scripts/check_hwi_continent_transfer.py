"""Repeat the frozen 537-boundary contrast after omitting each continent.

Use the scripts directory of f778fd07 on PYTHONPATH, as in the manuscript replay.
Arguments: verified frame ZIP and output JSON.
"""
import json
import sys
from pathlib import Path
from collections import Counter
from analyze_world_railstatus_bird_temporal_influence import prepare, average
from replay_archived_hwi_537_partition import FRAME_SHA, YEARS, load_zip

archive,output=map(Path,sys.argv[1:])
data=load_zip(archive,FRAME_SHA,'frozen_hwi_537_frame.json')
counts=Counter(r['continent'] for r in data['years'][YEARS[0]])
results={}
for omit in ['none',*sorted(counts)]:
    fits={}
    for y in YEARS:
        rows=[dict(r,a=tuple(r['a']),b=tuple(r['b']),block=tuple(r['block']),low_minus_high=-r['difference_jaccard'])
              for r in data['years'][y] if r['continent']!=omit]
        fits[y]=prepare(rows,tuple(data['model_fields']),'low_minus_high',False)
    summary={'pairs':len(rows),'varying_active_blocks':sum(len(v)>1 for v in
             ({r['cross_active_normal'] for r in rows if (r['continent'],r['block'])==block}
              for block in {(r['continent'],r['block']) for r in rows}))}
    if all(m is not None for m in fits.values()):
        assert all(m['keys']==fits[YEARS[0]]['keys'] for m in fits.values())
        avg=average(fits,YEARS,'active_minus_inactive')
        summary.update(estimate=avg['estimate'],interval=avg['interval95_approx'])
    results[omit]=summary
assert abs(results['none']['estimate']-.029358512149209343)<1e-8
output.write_text(json.dumps(results,indent=2,allow_nan=False)+'\n',encoding='utf8')
print(results)
