"""Run from repository root with OPENBLAS_NUM_THREADS=1."""
import gzip,hashlib,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t
from hwi_three_habitats import photo,retain,checked,FRAME_SHA,CROSS,CONTEXT,key,estimate,H
from bbs_hwi_family_ecology_20261215 import associations

def metrics(v):
    x=v.astype(int)
    assert x.shape==(21,6)
    k=x.sum(0)
    pairs=(x[:-1]*x[1:]).sum(0)
    run=np.zeros(6); longest=run.copy()
    for z in x:
        run=(run+1)*z
        longest=np.maximum(run,longest)
    return dict(cover=x.mean(),length=50*np.maximum(0,longest-1).mean(),
                excess=(pairs-k*(k-1)/21).mean()/20)

def interval(v):
    m=v.mean();w=t.ppf(.975,len(v)-1)*v.sem()
    return [m,m-w,m+w]

def main():
    fr,=checked(Path('github-actions-artifact-15469412617.zip'),FRAME_SHA,'frozen_hwi_537_frame.json')
    ctl=fr['model_fields']
    frame=pd.DataFrame([dict(r,year=int(y),edge=(tuple(r['a']),tuple(r['b']))) for y,rows in fr['years'].items() for r in rows])
    for path,sha in [('forest_rows.json','e5adfa46bb0455c096d5d4fcf2ca15bcf1c97bff040fca316f14ef78c3534431'),('habitat_counts.json','cba6916372c6d938ef09ecc914f2086fd23762b400348730fbb743bed0b949ca')]:
        assert hashlib.sha256(Path(path).read_bytes()).hexdigest()==sha
    d=photo(Path('habitat_counts.json'),Path('forest_rows.json'))
    d=d.merge(frame[['edge','year','difference_jaccard']+[k for k in ctl if k not in d]],on=['edge','year'],validate='1:1')
    assert len(d)==1611 and np.allclose(d.photo_difference,-d.difference_jaccard)
    f=Path('frequency_slopes.json')
    assert hashlib.sha256(f.read_bytes()).hexdigest()=='7e2c3250f9d2ae1233196d9324a02428e4cfe557945438645cddde24c452fe6b'
    freq=pd.DataFrame(json.loads(f.read_text())).query('refs>=4')
    freq.edge=freq.edge.map(key)
    d=d.merge(freq[['edge','year','main']],how='left',on=['edge','year'],validate='1:1')
    raw=Path('profiles.json.gz').read_bytes()
    data=json.loads(gzip.decompress(raw))
    assert data['stations_m']==list(range(-500,501,50))
    assert data['lateral_offsets_m']==[-65,-35,-15,15,35,65,-365,-335,-315,315,335,365]
    profiles={}
    for name,v in data['profiles'].items():
        i,s=name.split('_'); r=fr['years']['2023'][int(i)]
        assert r['cross_'+s+'_normal']
        v=np.array(v)
        if not v.all():continue
        e=tuple(r['a']),tuple(r['b'])
        row=profiles.setdefault(e,dict(edge=e))
        near,far=[metrics(np.isin(z,[20,30])) for z in np.hsplit(v,2)]
        for k in near:
            row[s+k]=near[k]-far[k]
            row[s+k+'ref']=far[k]
    p=d.merge(pd.DataFrame(profiles.values()),how='left',on='edge',validate='m:1')
    states=['active','inactive']
    out=dict(sha256=hashlib.sha256(raw).hexdigest(),profiles=len(data['profiles']),tiles=data['tiles'])
    for s,c in zip(states,CROSS):
        out[s]=int(p[s+'cover'].count()//3)
    for s,c in zip(states,CROSS):
        p=p[(p[c]==0)|p[s+'cover'].notna()].copy()
    p=p.fillna({s+k+u:0. for s in states for k in ['cover','length','excess'] for u in ['','ref']})
    paired=p[(p.year==2023)&(p[CROSS].sum(axis=1)==2)]
    out['support']={str(x):int(n) for x,n in p[p.year==2023].groupby(CROSS).size().items()}
    out['paired']={'edges':len(paired),'blocks':paired.block.nunique()}
    for k in ['cover','length','excess']:
        a,b=[paired.groupby('block')[s+k].mean() for s in states]
        out['paired'][k]=[interval(v) for v in (a,b,a-b)]
    def fit(z,targets,controls,k='excess',adjust=True):
        z=retain(z,targets)
        terms=[s+k for s in states]
        tmp=z.copy()
        for x in terms:tmp[x]/=100 if k=='length' else .1
        extra=[s+k+'ref' for s in states]
        if adjust:extra+=[s+j for s in states for j in ('cover','coverref')]
        result=associations(tmp,controls+extra,terms,targets,lambda v:np.vstack([v,v[0]-v[1]]))
        result.update(edges=len(z)//3,continents=z[z.year==2023].block.str[0].value_counts().to_dict())
        return result
    birds=['photo_low','photo_high','photo_difference']
    out['birds']=fit(p,birds,ctl)
    out['length']=fit(p,birds,ctl,'length')
    out['simple']=fit(p,birds,CONTEXT+CROSS)
    out['both_only']=fit(p[p[CROSS].sum(axis=1)==2],birds,CONTEXT)
    out['cover_only']=fit(p,birds,ctl,'cover',False)
    out['frequency']=fit(p,['main'],ctl)
    for h in H:
        out[h]=fit(p[p[h+'_min']>=1],[h+'_low',h+'_high',h],ctl)
    out['original_birds']=estimate(d,birds,ctl)['fit']['photo_difference']
    out['original_frequency']=estimate(retain(d,['main']),['main'],ctl)['fit']['main']
    out['subset_frequency']=estimate(retain(p,['main']),['main'],ctl)['fit']['main']
    out['subset_birds']=estimate(p,birds,ctl)['fit']['photo_difference']
    extra=[]
    for s,c in zip(states,CROSS):
        for k in ('cover','coverref','excess','excessref'):
            x=s+k
            p[x]=p[x]-p[c]*p.loc[p[c]==1,x].mean()
            extra.append(x)
    out['adjusted_birds']=estimate(p,birds,ctl+extra)['fit']['photo_difference']
    out['adjusted_frequency']=estimate(retain(p,['main']),['main'],ctl+extra)['fit']['main']
    print(json.dumps(out,indent=2,allow_nan=False))
if __name__=='__main__':main()
