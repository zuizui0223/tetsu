"""Fixed regional reference cohort, temporal diagnostics, and same-sample attenuation."""
from hwi_lineage import d,ctl,CROSS,CONTEXT
from pathlib import Path
import numpy as np,pandas as pd,json,hashlib
from scipy.stats import t

def model(z,targets,controls,additional=(),predictor=None):
    keys=list(dict.fromkeys([*controls,*additional,*CROSS,*targets,*([predictor] if predictor else [])]))
    z=z.dropna(subset=keys).copy()
    if not len(z):return {}
    # All targets and adjustment variants within a comparison share the same rows.
    cols=[k for k in controls if k not in CROSS]+list(additional)+CROSS+targets
    if predictor:cols.append(predictor)
    group=z.groupby(['block','year'])
    m=(z[cols]-group[cols].transform('mean')).values/np.sqrt(group.year.transform('size').values[:,None])
    blocks=z.block.unique()
    blocks=[b for b in blocks if z.block.map(lambda x:x==b).sum()>1]
    bix=z.block.map({b:i for i,b in enumerate(blocks)}).fillna(-1).values
    k=len(cols)-len(targets)-2-int(bool(predictor))
    def solve(mask):
        v=m[mask]
        C=v[:,:k];X=v[:,k:k+2];Y=v[:,k+2:k+2+len(targets)]
        if predictor:C=np.column_stack([C,v[:,-1]])
        Z=np.column_stack([X,Y])
        Z-=C@np.linalg.lstsq(C,Z,rcond=1e-9)[0]
        if np.linalg.matrix_rank(Z[:,:2],tol=1e-9)<2:return None
        return np.array([1.,-1.])@np.linalg.lstsq(Z[:,:2],Z[:,2:],rcond=1e-9)[0]
    mu=solve(np.ones(len(z),bool))
    if mu is None:return {}
    jack=[solve(bix!=i) for i in range(len(blocks))]
    out=dict(edges=z.edge.nunique(),rows=len(z),blocks=len(blocks),varying={k:int((z.groupby('block')[k].nunique()>1).sum()) for k in CROSS},fit={})
    for i,k in enumerate(targets):
        ci=None
        if all(v is not None for v in jack) and len(jack)>2:
            se=np.std(np.stack(jack)[:,i])*np.sqrt(len(blocks)-1)
            w=t.ppf(.975,len(blocks)-1)*se
            ci=[mu[i]-w,mu[i]+w]
        out['fit'][k]=dict(value=mu[i],ci=ci)
    return out

def path(z,control,baseline,exposure,outcome):
    z=z.dropna(subset=baseline+[exposure,outcome]).copy()
    cols=[k for k in control if k not in CROSS]+baseline+CROSS+[exposure,outcome]
    by=z.groupby('block')
    m=(z[cols]-by[cols].transform('mean')).values/np.sqrt(by.year.transform('size').values[:,None])
    def solve(v):
        c,b=v[:,:-4],v[:,-4:]
        b=b-c@np.linalg.lstsq(c,b,rcond=1e-9)[0]
        if np.linalg.matrix_rank(b[:,:3],tol=1e-9)<3:return None
        a=np.array([1.,-1.])@np.linalg.lstsq(b[:,:2],b[:,2],rcond=1e-9)[0]
        total=np.array([1.,-1.])@np.linalg.lstsq(b[:,:2],b[:,3],rcond=1e-9)[0]
        beta=np.linalg.lstsq(b[:,:3],b[:,3],rcond=1e-9)[0]
        direct=beta[0]-beta[1]
        assert abs(total-direct-a*beta[2])<1e-8
        return np.array([a,beta[2],total,direct,total-direct])
    blocks=[b for b,g in by if len(g)>1]
    mu=solve(m);jack=[solve(m[z.block.map(lambda x:x!=b)]) for b in blocks]
    out=dict(edges=len(z),blocks=len(blocks),varying={k:int((by[k].nunique()>1).sum()) for k in CROSS})
    if mu is None:return out
    for i,k in enumerate(['a','b','total','direct','attenuation']):
        ci=None
        if all(v is not None for v in jack) and len(jack)>2:
            w=t.ppf(.975,len(jack)-1)*np.std(np.stack(jack)[:,i])*np.sqrt(len(jack)-1)
            ci=[mu[i]-w,mu[i]+w]
        out[k]=dict(value=mu[i],ci=ci)
    return out

def main():
    raw=Path('temporal_frequency.json').read_bytes()
    assert hashlib.sha256(raw).hexdigest()=='05350ec40b4af1b28aec5a1be5a165d0e97cde9c66a25371fb28e2a080ac10fd'
    rows=pd.DataFrame(json.loads(raw));rows.edge=rows.edge.map(lambda e:tuple(map(tuple,e)))
    p=d.merge(rows,on=['edge','year'],validate='1:1')
    assert len(p)==1611
    out=dict(sha=hashlib.sha256(raw).hexdigest())
    for tag in ['main','split']:
        q=p.rename(columns={k:k[len(tag):] for k in p if k.startswith(tag)}).copy()
        a=out[tag]={}
        years=['2018_2022','2023','2024','2025']
        q=q.dropna(subset=['pool']+['F'+y for y in years])
        q=q[q.groupby('edge').year.transform('size')==3]
        a['pool']=q.pool.quantile([0,.25,.5,.75,1]).tolist()
        a['refs']=q.refs.quantile([0,.25,.5,.75,1]).tolist()
        for kind in ['F','H']:
            q[kind+'now']=[q.at[i,kind+str(y)] for i,y in zip(q.index,q.year)]
            q[kind+'change']=q[kind+'2025']-q[kind+'2023']
            q[kind+'vsprior']=q[kind+'now']-q[kind+'2018_2022']
        for k in ['marg','both','union','jacc','j2018_2022']:
            q[k+'now']=[q.at[i,str(y)+k] for i,y in zip(q.index,q.year)]
        q['jcurrent']=[q.at[i,str(y)+'j'+str(y)] for i,y in zip(q.index,q.year)]
        q['change_prior']=q.j2018_2022now-q.jaccnow
        q['change_current']=q.jcurrent-q.jaccnow
        q['current_minus_prior']=q.jcurrent-q.j2018_2022now
        cols=['photo_difference','F2018_2022','Fnow','Fchange','Fvsprior','H2018_2022','Hnow','Hchange','margnow','bothnow','unionnow','jaccnow','j2018_2022now','jcurrent','change_prior','change_current','current_minus_prior']
        a['panel']=model(q,cols,ctl)
        a['simple']=model(q,cols,CONTEXT)
        a['byyear']={str(y):model(g,cols,ctl) for y,g in q.groupby('year')}
        single=q[q.year==2025].copy()
        single['changeF']=single.F2024-single.F2023
        single['changeJ']=single['2025jacc']-single['2023jacc']
        a['temporal']=model(single,['F2023','F2024','F2025','changeF','2023jacc','2025jacc','changeJ'],ctl)
        for label,m,y,prior in [('prior','F2018_2022','2025jacc',[]),('concurrent','F2025','2025jacc',[]),('prospective','changeF','2025jacc',['F2018_2022','F2023','2023jacc']),('future','F2025','2023jacc',['F2018_2022','F2023']),('past','F2023','2025jacc',['F2018_2022'])]:
            a[label]=path(single,ctl,prior,m,y)
        a['historical']=model(single,['2018_2022jacc','2018_2022marg','2025jacc','2025marg'],ctl)
        mid=q[q.year==2024].copy()
        a['lag2024']=path(mid,ctl,['F2018_2022','2023jacc'],'F2023','2024jacc')
        a['lead2024']=path(mid,ctl,['F2018_2022','2023jacc'],'F2025','2024jacc')
        a['prospective_simple']=path(single,CONTEXT,['F2018_2022','F2023','2023jacc'],'changeF','2025jacc')
        a['prospective_leaveNA']=path(single[single.block.str[0]!='North America'],CONTEXT,['F2018_2022','F2023','2023jacc'],'changeF','2025jacc')
    print(json.dumps(out,allow_nan=False,default=int,indent=2))
if __name__=='__main__':main()
