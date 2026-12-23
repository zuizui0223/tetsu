"""Orientation randomization with birds and crossing states kept fixed.
Reuse frozen directional-frequency outcome artifacts; no new bird observations.
"""
from hwi_directional_frequency_fit import p,s,geo,ctl,CROSS,CONTEXT
import json
from pathlib import Path
import numpy as np,pandas as pd

def analyze(km,control,strict=True):
    z=p[p.ncells>=4].copy()
    for st in ['active','inactive']:
        g=geo[(geo.km==km)&(geo.state==st)].set_index('edge')
        present=z['cross_'+st+'_normal']>0
        z['a_'+st]=(z.edge.map(g['alignment'])-.5).where(present,0)
        z['n_'+st]=np.log1p(z.edge.map(g.n).where(present,0))
    ac=['a_active','a_inactive'];cs=[k for k in control if k not in CROSS]+['n_active','n_inactive']+list(CROSS)
    z=z.dropna(subset=ac+cs)
    z=z[z.groupby('edge').year.transform('size')==3].copy()
    z=z.reset_index(drop=True)
    e=z.drop_duplicates('edge').reset_index(drop=True)
    idx=z.edge.map(dict(zip(e.edge,range(len(e))))).to_numpy(int)
    A=e[ac].to_numpy()
    e['axis']=e.edge.map(lambda ab:int(ab[0][0]==ab[1][0]))
    # Jointly reassign the active and inactive alignment vectors only among
    # boundaries with the same block, axis and crossing-state combination.
    keys=['block',*CROSS]+(['axis'] if strict else [])
    groups=[np.array(g.index) for _,g in e.groupby(keys) if len(g)>1 and np.max(np.ptp(A[g.index],axis=0))>1e-12]
    moved=np.concatenate(groups) if groups else np.array([],int)
    rng=np.random.default_rng(12022026)
    def centered(z,values):
        code=pd.factorize(list(zip(z.block,z.year)) if False else pd.Series(list(zip(z.block,z.year))))[0]
        n=np.bincount(code)
        accum=np.zeros((len(n),values.shape[1]))
        np.add.at(accum,code,values)
        return (values-accum[code]/n[code,None])/np.sqrt(n[code,None])
    Y=s[z.i.to_numpy()]
    raw=Y[:,:,0]
    excess=raw-Y[:,:,1:].mean(2)
    Y=np.column_stack([raw,raw[:,0]-raw[:,1],excess,excess[:,0]-excess[:,1]])
    def prep(mask):
        zz=z.loc[mask]
        C=centered(zz,zz[cs].to_numpy())
        u,sv,v=np.linalg.svd(C,full_matrices=False)
        U=u[:,sv>sv[0]*1e-10]
        YY=centered(zz,Y[mask]); YY-=U@(U.T@YY)
        ii=idx[mask]
        def solve(a):
            X=centered(zz,a[ii])
            X-=U@(U.T@X)
            if np.linalg.matrix_rank(X,tol=1e-8)<2:return np.full((3,6),np.nan)
            beta=np.linalg.lstsq(X,YY,rcond=1e-10)[0]
            return np.vstack([beta,beta[0]-beta[1]])
        return solve
    full=prep(np.ones(len(z),bool))
    obs=full(A)
    # Retain both original raw Jaccard difference and occurrence-randomization excess.
    null=[]
    for b in range(999):
        Q=A.copy()
        for g in groups:Q[g]=A[rng.permutation(g)]
        null.append(full(Q))
    null=np.array(null)
    names=['raw_low','raw_high','raw_relative','excess_low','excess_high','excess_relative']
    terms=['active','inactive','difference']
    out=dict(edges=int(len(e)),blocks=int(e.block.nunique()),moveable_edges=int(len(moved)),moveable_active=int((e.iloc[moved][CROSS[0]]>0).sum()),moveable_inactive=int((e.iloc[moved][CROSS[1]]>0).sum()),groups=len(groups),permutation={},leave_continent={},year={})
    for j,term in enumerate(terms):
        out['permutation'][term]={}
        for i,name in enumerate(names):
            n=null[:,j,i]; n=n[np.isfinite(n)]
            if not np.isfinite(obs[j,i]) or not len(n):continue
            out['permutation'][term][name]=dict(observed=float(obs[j,i]),null_mean=float(n.mean()),null95=np.quantile(n,[.025,.975]).tolist(),p_upper=float((1+(n>=obs[j,i]).sum())/(len(n)+1)),draws=int(len(n)))
    for continent in sorted(z.block.str[0].unique()):
        mask=(z.block.str[0]!=continent).to_numpy()
        out['leave_continent'][continent]=dict(edges=int(z.loc[mask,'edge'].nunique()),coef=prep(mask)(A).tolist())
    for year in sorted(z.year.unique()):
        mask=(z.year==year).to_numpy()
        out['year'][str(year)]=prep(mask)(A).tolist()
    out['coef_axes']=[terms,names]
    return out

if __name__=='__main__':
    prior=json.loads(Path('directional_results.json').read_text())
    print('PRIOR_SENSITIVITY')
    for label,r in prior.items():
        if not r.get('fit'):continue
        print(label,r['edges'],{g:{k: [round(v['excess'],5),v['p_upper'],v['ci']] for k,v in r['fit'][g].items() if k in ['active_alignment','alignment_difference']} for g in ['low','relative']})
    result={}
    for km,controls,strict,label in [(1,ctl,True,'primary'),(1,ctl,False,'block_state'),(1,CONTEXT,True,'context'),(5,ctl,True,'5km')]:
        result[label]=analyze(km,controls,strict)
        r=result[label]
        print('ORIENTATION_RESULT',label,json.dumps(r,allow_nan=True),flush=True)
    Path('directional_orientation_robustness.json').write_text(json.dumps(result,indent=2,allow_nan=True))
