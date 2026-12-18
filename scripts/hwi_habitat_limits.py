"""Global exploratory test of low vegetation amount and continuity. Run in repo root."""
import json,hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t
from hwi_three_habitats import photo,retain,support,CROSS,CONTEXT
from analyze_hwi_reach_vegetation_prediction import read,FRAME_SHA,MEAS_SHA

def inputs():
    for path,sha in [('forest_rows.json','e5adfa46bb0455c096d5d4fcf2ca15bcf1c97bff040fca316f14ef78c3534431'),('habitat_counts.json','cba6916372c6d938ef09ecc914f2086fd23762b400348730fbb743bed0b949ca')]:
        assert hashlib.sha256(Path(path).read_bytes()).hexdigest()==sha
    d=photo(Path('habitat_counts.json'),Path('forest_rows.json'))
    f,=read(Path('github-actions-artifact-15469412617.zip'),FRAME_SHA,'frozen_hwi_537_frame.json')
    m,=read(Path('github-actions-artifact-16022585926.zip'),MEAS_SHA,'hwi_vegetation_measurement.json')
    controls=f['model_fields']
    frame=pd.DataFrame([dict(r,year=int(y),edge=(tuple(r['a']),tuple(r['b']))) for y,rows in f['years'].items() for r in rows])
    d=d.merge(frame[['edge','year','difference_jaccard']+[k for k in controls if k not in d]],on=['edge','year'],validate='1:1')
    assert len(d)==1611 and np.allclose(d.photo_difference,-d.difference_jaccard)
    rows=[]
    for r in m['rows']:
        if not r['measurement_complete']:continue
        low=r['measurement']['low_natural_vegetation']
        c=low['cover_fraction'];s=low['spanning_area_fraction']
        assert 0<=s<=c<=1 and len(r['windows'])==9
        rows.append(dict(edge=(tuple(r['a']),tuple(r['b'])),cover=c,scarcity=1-c,
                 disconnected=1-s/c if c else np.nan,nonspan=c-s,woody=r['measurement']['woody']['cover_fraction']))
    p=d.merge(pd.DataFrame(rows),on='edge',validate='m:1')
    assert len(p)==529*3
    return p,controls

def model(d,ctl,targets,second='disconnected',joint=False,curve=False):
    d=retain(d,targets+['scarcity',second])
    d=d.copy()
    out=dict(support=support(d),corr=float(d.scarcity.corr(d[second])))
    a,b=CROSS
    xs=['scarcity',second]
    terms=[a,b]
    for col in xs:
        q1,q3=np.quantile(d[col],[.25,.75])
        out[col]=[q1,q3]
        d[col]=(d[col]-(q1+q3)/2)/(q3-q1)
        for rail in CROSS:
            d[rail+col]=d[col]*d[rail]
            terms.append(rail+col)
    controls=[x for x in ctl if x not in CROSS]+xs+['woody']
    if curve:
        for power in [2,3]:
            col='power'+str(power)
            d[col]=d.scarcity**power
            controls.append(col)
            for rail in CROSS:
                d[rail+col]=d[col]*d[rail]
                controls.append(rail+col)
    if joint:
        d['both']=d[a]*d[b]
        controls.append('both')
        for col in xs:
            d['both'+col]=d.both*d[col]
            controls.append('both'+col)
    blocks=[x for x,n in d[d.year==2023].groupby('block').size().items() if n>1]
    arrays=[]
    for y,g in d.groupby('year'):
        by=g.groupby('block')
        cols=controls+terms+targets
        mat=(g[cols]-by[cols].transform('mean')).to_numpy()/np.sqrt(by.year.transform('size').to_numpy()[:,None])
        ix=g.block.map({k:i for i,k in enumerate(blocks)}).fillna(-1).to_numpy()
        arrays.append((mat,ix))
    def solve(omit):
        values=[]
        for mat,ix in arrays:
            M=mat[ix!=omit]
            c,z=M[:,:len(controls)],M[:,len(controls):]
            z=z-c@np.linalg.lstsq(c,z,rcond=1e-10)[0]
            co,_,rank,_=np.linalg.lstsq(z[:,:6],z[:,6:],rcond=1e-10)
            if rank<6:return None
            values.append(co[::2]-co[1::2])
        return np.stack(values)
    annual=solve(-2)
    loo=[solve(i) for i in range(len(blocks))]
    if annual is None or any(q is None for q in loo):return out
    jack=np.stack(loo).mean(1)
    mu=annual.mean(0)
    se=jack.std(axis=0)*np.sqrt(len(blocks)-1)
    delta=se*t.ppf(.975,len(blocks)-1)
    for i,col in enumerate(['mid']+xs):
        out[col+'_fit']={k:dict(value=mu[i,j],ci=[mu[i,j]-delta[i,j],mu[i,j]+delta[i,j]],
                p=2*t.sf(abs(mu[i,j]/se[i,j]),len(blocks)-1),annual=annual[:,i,j].tolist(),
                omit=[min(jack[:,i,j]),max(jack[:,i,j])]) for j,k in enumerate(targets)}
    return out

if __name__=='__main__':
    d,c=inputs()
    ans={'zero_cover':int((d.cover==0).sum()/3),'cover_under_5pct':int((d.cover<.05).sum()/3)}
    d['shrub_minus_all']=d.Shrubland-d.photo_difference
    for name,p,targets in [('all',d,['photo_difference','photo_low','photo_high']),
        ('shrub',d[d.Shrubland_min>=1],['Shrubland','Shrubland_low','Shrubland_high','photo_difference','shrub_minus_all']),
        ('grass',d[d.Grassland_min>=1],['Grassland']),
        ('woodland',d[d.Woodland_min>=1],['Woodland'])]:
        ans[name]=model(p,c,targets)
        if name in ['all','shrub']:
            ans[name+'_without_effort']=model(p,[k for k in c if not any(t in k for t in ('observations','observers','species'))],targets)
            ans[name+'_curve']=model(p,c,targets,curve=True)
            ans[name+'_joint']=model(p,c,targets,joint=True)
            ans[name+'_area']=model(p,c,targets,second='nonspan')
            ans[name+'_5pct']=model(p[p.cover>=.05],c,targets)
            ans[name+'_simple']=model(p,CONTEXT,targets)
    print(json.dumps(ans,indent=2,allow_nan=False))
