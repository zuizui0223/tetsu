"""Collect only aggregate opposite-observer comparisons during the audited replay."""
import gzip,json,sys
from pathlib import Path
import reconstruct_hwi_dated_archive_aggregates as replay

frame=json.loads(gzip.decompress((replay.DOCS/'bbs_landscape_frame.json.gz').read_bytes()))['rows']
assert len(frame)==1611
labels={}
old_build=replay.build_traits
old_period=replay.rebuild_period
output=[]

def build(a,m,taxa_path,h,report):
    import scan_world_railstatus_bird_avonet_guilds as av
    original=av.match
    def match(rows,names):
        groups,qa=original(rows,names)
        for row in rows:
            ids=names.get(av.norm(row['Species1']),[])
            if len(ids)==1 and ids[0] in groups:
                if row['Habitat'] in ('','NA'): continue
                labels[ids[0]]=row['Habitat']=='Forest'
        print('Habitat classified', len(labels), 'of', len(groups))
        return groups,qa
    av.match=match
    try:
        return old_build(a,m,taxa_path,h,report)
    finally:
        av.match=original

def comparison(a,b):
    return sum(len(x & y)/len(x | y) for x,y in zip(a,b[::-1]))/2

def collect(path,period,canonical,original,conditional,h,av,ch):
    full,gg,n=old_period(path,period,canonical,original,conditional,h,av,ch)
    if period=='2018_2022':
        return full,gg,n
    for r in frame:
        if str(r['year'])!=period: continue
        result=dict(edge=r['edge'],year=r['year'])
        for group in ['low','high']:
            sides=[gg[group+'_HWI'][tuple(c)][4] for c in r['edge']]
            assert abs(comparison(*sides)-r['photo_'+group])<1e-10
            for label,value in [('forest',True),('other',False)]:
                sets=[[{s for s in half if labels.get(s)==value} for half in cell] for cell in sides]
                key=label+'_'+group
                result[key+'_min']=min(len(x) for cell in sets for x in cell)
                if result[key+'_min']>0:
                    result[key]=comparison(*sets)
        output.append(result)
    return full,gg,n

if __name__=='__main__':
    replay.build_traits=build
    replay.rebuild_period=collect
    replay.main()
    assert len(output)==1611
    Path('results/forest_rows.json').write_text(json.dumps(output,allow_nan=False))
    print('Matched all 3222 original group similarities')
