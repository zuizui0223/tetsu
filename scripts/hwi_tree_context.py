"""From repo root run python scripts/hwi_tree_context.py avonet.csv [forest_rows.json]."""
from bbs_hwi_family_ecology_20261215 import (read, key, presence, complete, support, CONTEXT, CROSS, estimate, associations)
import hashlib,sys,json
import numpy as np
import pandas as pd
from pathlib import Path

def panel():
    d=pd.DataFrame(read("bbs_landscape_frame.json.gz")["rows"])
    d.edge=d.edge.map(key)
    d.block=d.block.map(tuple)
    assert len(d)==1611 and not d.duplicated(['year','edge']).any()
    assert np.allclose(d.photo_low-d.photo_high,d.photo_difference)
    return d

def bbs(d,path):
    assert hashlib.sha256(path.read_bytes()).hexdigest()=="a8f0e0c889a05485f306029433cd45068836324e2bc6cf5b1ed8e34417f3d5fe"
    traits=pd.read_csv(path).set_index("Species1")
    det={(tuple(r['cell']),r['year']):presence(r) for r in read('bbs_cell_incidences.json.gz')['rows']}
    rows=[]
    for r in d.to_dict('records'):
        if not all((c,r['year']) in det for c in r['edge']):continue
        a,b=[det[c,r['year']] for c in r['edge']]
        for g in ['low','high']:
            names=sorted(set(a[g])|set(b[g]))
            f=traits.loc[names,'Habitat']
            assert f.notna().all()
            x,y=[np.array([v[g].get(n,0) for n in names]) for v in (a,b)]
            for label,mask in [('forest',f=='Forest'),('other',f!='Forest'),('all',f.notna())]:
                u=(x+y-x*y)[mask].sum()
                r[label+'_'+g]=(x*y)[mask].sum()/u if u else np.nan
        rows.append(r)
    return pd.DataFrame(rows)

def differences(df):
    for g in ['forest','other']:
        df[g]=df[g+'_low']-df[g+'_high']
    df['interaction']=df.forest-df.other
    return complete(df,['interaction'])

def fit(df,targets):
    df=df.copy()
    tree='mean_tree_consensus_fullcell'
    q1,q3=df.loc[df.year==2023,tree].quantile([.25,.75])
    z=(df[tree]-q1)/(q3-q1)
    extra=['ax','ix']
    for x,u in zip(CROSS,extra): df[u]=df[x]*z
    result={'support':support(df),'tree_quartiles':[q1,q3]}
    if result['support']['informative_blocks']<5 or estimate(df,CONTEXT,CROSS+extra,targets) is None:return result
    result['constant']=associations(df,CONTEXT,CROSS,targets,lambda v:(v[0]-v[1])[None,:])
    def contrasts(v):
        base=v[0]-v[1]
        shift=v[2]-v[3]
        return np.vstack([base,base+shift,shift])
    result['q1_q3_shift']=associations(df,CONTEXT,CROSS+extra,targets,contrasts)
    # Test sensitivity to broad geographic sorting of the tree gradient.
    df['local_tree']=df[tree]-df.groupby(['block','year'])[tree].transform('mean')
    for x,u in zip(CROSS,extra):df[u]=df[x]*df.local_tree/(q3-q1)
    if estimate(df,CONTEXT,CROSS+extra,targets) is not None:
        result['local_shift']=associations(df,CONTEXT,CROSS+extra,targets,lambda v:(v[2]-v[3])[None,:])
    return result

if __name__=='__main__':
    d=panel()
    b=differences(bbs(d,Path(sys.argv[1])))
    b['all_diff']=b.all_low-b.all_high
    ans={'global':fit(d,['photo_difference','photo_low','photo_high']),
         'bbs':fit(b,['forest','other','interaction','all_diff','photo_difference'])}
    assert abs(ans['bbs']['constant']['forest'][0]['estimate']-.1178)<.00005
    if len(sys.argv)>2:
        raw=pd.DataFrame(json.loads(Path(sys.argv[2]).read_text()))
        raw.edge=raw.edge.map(key)
        merged=d.merge(raw,on=['edge','year'],validate='1:1')
        assert len(merged)==1611
        for minimum in (1,3,5):
            e=differences(merged[merged.filter(regex='_min$').min(axis=1)>=minimum].copy())
            ans['photo_min'+str(minimum)]=fit(e,['forest','other','interaction','photo_difference']) if len(e) else None
    print(json.dumps(ans,allow_nan=False,indent=2))
