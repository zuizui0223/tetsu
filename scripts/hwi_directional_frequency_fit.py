"""Fixed-frequency directional test, pooled block-year regressions and block jackknife."""
import json
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import t
from hwi_lineage import d,ctl,CROSS,CONTEXT
def key(x):return tuple(map(tuple,x))
raw=np.load('directional_null.npz')
lookup={(key(e),int(y)):i for i,(e,y) in enumerate(zip(raw['edges'],raw['years']))}
p=d.copy()
s=raw['sims'][[lookup[e,int(y)] for e,y in zip(p.edge,p.year)]]
assert np.allclose(s[:,0,0]-s[:,1,0],p.photo_difference)
p['i']=np.arange(len(p))
cells={}
for b,g in p.groupby('block'):
    cells[b]=len({c for e in g.edge for c in e})
p['ncells']=p.block.map(cells)
geo=pd.DataFrame(json.loads(Path('geometry_alignment.json').read_text()))
geo.edge=geo.edge.map(key)
# primary: relative low-high Jaccard contrast; explicit absolute low and high as diagnostics.
terms={'active_alignment':[0,0,1,0],'inactive_alignment':[0,0,0,1],'alignment_difference':[0,0,1,-1],
       'active_minus_inactive_at_half':[1,-1,0,0]}
def run(km,mincells,control,median=False):
    z=p[p.ncells>=mincells].copy()
    for st in ['active','inactive']:
        g=geo[(geo.km==km)&(geo.state==st)].set_index('edge')
        a=z.edge.map(g['median' if median else 'alignment'])
        n=z.edge.map(g.n)
        present=z['cross_'+st+'_normal']>0
        z['a_'+st]=(a-.5).where(present,0)
        z['n_'+st]=np.log1p(n.where(present,0))
    predictors=[*CROSS,'a_active','a_inactive']
    cs=[k for k in control if k not in CROSS]+['n_active','n_inactive']
    z=z.dropna(subset=cs+predictors).copy()
    z=z[z.groupby('edge').year.transform('size')==3]
    if len(z)==0:return {}
    by=z.groupby(['block','year'])
    mat=(z[cs+predictors]-by[cs+predictors].transform('mean')).to_numpy()/np.sqrt(by.year.transform('size').values[:,None])
    scale=np.sqrt(by.year.transform('size').values)
    # outcome centered via identical weighting, including every null draw
    Y=s[z.i.to_numpy()]
    Y=np.concatenate([Y,Y[:,0:1,:]-Y[:,1:2,:]],axis=1)
    shape=Y.shape[1:];Y=Y.reshape(len(z),-1)
    df=pd.DataFrame(Y,index=z.index)
    Y=(df-df.groupby([z.block,z.year]).transform('mean')).to_numpy()/scale[:,None]
    blocks=[b for b,g in z.groupby('block') if g.edge.nunique()>1]
    bi=z.block.map({b:i for i,b in enumerate(blocks)}).fillna(-1).to_numpy()
    def solve(mask,all_draws):
        C,X=mat[mask,:-4],mat[mask,-4:]
        X=X-C@np.linalg.lstsq(C,X,rcond=1e-10)[0]
        if np.linalg.matrix_rank(X,tol=1e-8)<4:return None
        W=np.linalg.pinv(X,rcond=1e-10)
        if all_draws:return (W@Y[mask]).reshape(4,*shape)
        obs=Y[mask].reshape(-1,*shape)
        return W@(obs[:,:,0]-obs[:,:,1:].mean(2))
    mu=solve(np.ones(len(z),bool),True)
    if mu is None:return {'rank_failure':True,'edges':z.edge.nunique()}
    jack=[solve(bi!=i,False) for i in range(len(blocks))]
    good=all(x is not None for x in jack)
    out=dict(edges=int(z.edge.nunique()),blocks=len(blocks),continents=z[z.year==2023].block.str[0].value_counts().to_dict(),
             states=z[z.year==2023].groupby(CROSS).size().rename('n').reset_index().to_dict('records'),fit={})
    for g,name in enumerate(['low','high','relative']):
        out['fit'][name]={}
        for term,v in terms.items():
            a=np.array(v)@mu[:,g,:];obs=a[0];null=a[1:];delta=obs-null.mean()
            ci=None
            if good:
                j=np.array([np.array(v)@x[:,g] for x in jack])
                w=t.ppf(.975,len(j)-1)*j.std()*np.sqrt(len(j)-1)
                ci=[float(delta-w),float(delta+w)]
            out['fit'][name][term]=dict(observed=float(obs),null_mean=float(null.mean()),excess=float(delta),ci=ci,null_interval=np.quantile(null,[.025,.975]).tolist(),p_upper=float((1+sum(null>=obs))/len(a)),p_lower=float((1+sum(null<=obs))/len(a)),chain_excess=[float(obs-null[:100].mean()),float(obs-null[100:].mean())])
    return out
if __name__=='__main__':
    result={}
    for km in [1,5]:
        for nc in [4,2]:
            for label,cs in [('full',ctl),('context',CONTEXT)]:
                result[f'{km}km_min{nc}_{label}']=run(km,nc,cs)
    result['median_alignment']=run(1,4,ctl,True)
    Path('directional_results.json').write_text(json.dumps(result,allow_nan=False))
    print(json.dumps(result['1km_min4_full'],indent=2))
