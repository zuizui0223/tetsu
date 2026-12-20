"""Same-sample nested terrain/vegetation adjustment of HWI directional continuity.
Bird frequency null draws are unchanged; orientation placement null retains birds.
"""
from hwi_directional_frequency_fit import p,s,geo,ctl,CROSS,CONTEXT
import numpy as np,pandas as pd,json
from scipy.stats import t
from pathlib import Path
env=pd.DataFrame(json.loads(Path('direction_environment.json').read_text()))
env.edge=env.edge.map(lambda e:tuple(map(tuple,e)))
assert not env.duplicated(['edge','state','km']).any()
cross=pd.DataFrame(json.loads(Path('rail_environment_crossings.json').read_text()))
cross['key']=cross.key.map(lambda e:tuple(map(tuple,e)))
replay=cross.groupby(['key','state','km']).align.agg(['size','mean']).reset_index()
check=geo.merge(replay,left_on=['edge','state','km'],right_on=['key','state','km'],validate='1:1')
assert len(check)==len(geo)==len(replay)
assert np.array_equal(check.n,check['size']) and np.allclose(check.alignment,check['mean'],atol=1e-12)
print('Exact track orientation replay:',len(check),flush=True)
names=['low','high','relative']
metric=['terrain','cover','wood','lowveg']
def centered(z,values):
    code=pd.factorize(pd.Series(list(zip(z.block,z.year))))[0]
    n=np.bincount(code)
    accum=np.zeros((len(n),values.shape[1]));np.add.at(accum,code,values)
    return (values-accum[code]/n[code,None])/np.sqrt(n[code,None])
def setup(km,bg,control):
    z=p[p.ncells>=4].copy()
    a_cols=['a_active','a_inactive'];base=[k for k in control if k not in CROSS]+list(CROSS)+['n_active','n_inactive']
    eco={}
    for st in ['active','inactive']:
        g=geo[(geo.km==km)&(geo.state==st)].set_index('edge')
        present=z['cross_'+st+'_normal']>0
        z['a_'+st]=(z.edge.map(g.alignment)-.5).where(present,0)
        z['n_'+st]=np.log1p(z.edge.map(g.n).where(present,0))
    for st in ['background','active','inactive']:
        g=env[(env.km==(bg if st=='background' else km))&(env.state==st)].set_index('edge')
        present=np.ones(len(z),bool) if st=='background' else z['cross_'+st+'_normal']>0
        eligible=z.edge.map(g.eligible).fillna(False).astype(bool)
        z[st+'_eligible']=~present|eligible
        for m in metric:
            a=z.edge.map(g[m+'_normal']);b=z.edge.map(g[m+'_tangent'])
            if m=='terrain':a=np.log1p(a);b=np.log1p(b)
            for tag,val in [('mean',(a+b)/2),('axis',a-b)]:
                field=st+'_'+m+'_'+tag
                z[field]=val.where(present,0)
                eco.setdefault('terrain' if m=='terrain' else 'vegetation',[]).append(field)
        # Include sampling support as nuisance, not a continuity measure.
        f=st+'_fraction';z[f]=(z.edge.map(g.valid)/z.edge.map(g.total)).where(present,0)
        eco.setdefault('coverage',[]).append(f)
    z=z.dropna(subset=base+a_cols)
    z=z[z.groupby('edge').year.transform('size')==3]
    original=int(z.edge.nunique())
    z=z[z[[st+'_eligible' for st in ['background','active','inactive']]].all(axis=1)].dropna(subset=sum(eco.values(),[]))
    z=z[z.groupby('edge').year.transform('size')==3].reset_index(drop=True)
    return z,base,a_cols,eco,original

def analyze(km,bg,control,perms=999):
    z,base,ac,eco,original=setup(km,bg,control)
    if z.edge.nunique()<50:return {'status':'insufficient','edges':int(z.edge.nunique()),'original':original}
    e=z.drop_duplicates('edge').reset_index(drop=True)
    idx=z.edge.map(dict(zip(e.edge,range(len(e))))).to_numpy(int)
    A=e[ac].to_numpy()
    e['axis']=e.edge.map(lambda ab:int(ab[0][0]==ab[1][0]))
    groups=[np.array(g.index) for _,g in e.groupby(['block',*CROSS,'axis']) if len(g)>1 and np.max(np.ptp(A[g.index],axis=0))>1e-12]
    moved=np.concatenate(groups) if groups else np.array([],int)
    Y=s[z.i.to_numpy()];Y=np.concatenate([Y,Y[:,0:1,:]-Y[:,1:2,:]],axis=1)
    shape=Y.shape[1:]
    Y=Y.reshape(len(Y),-1)
    blocks=z.block.unique()
    terms=['active','inactive','difference']
    RNG=np.random.default_rng(20261220)
    result=dict(edges=int(len(e)),original_edges=original,blocks=int(e.block.nunique()),moveable=int(len(moved)),groups=len(groups),continents=e.block.str[0].value_counts().to_dict(),models={})
    for label,cs in [('baseline',base),('terrain',base+eco['coverage']+eco['terrain']),('vegetation',base+eco['coverage']+eco['vegetation']),('background',base+[x for x in sum(eco.values(),[]) if x.startswith('background_')]),('full_environment',base+sum(eco.values(),[]))]:
        def prepare(mask):
            zz=z.loc[mask];ii=idx[mask]
            C=centered(zz,zz[cs].to_numpy())
            u,sv,v=np.linalg.svd(C,full_matrices=False)
            U=u[:,sv>sv[0]*1e-10]
            YY=centered(zz,Y[mask]); YY-=U@(U.T@YY)
            def solve(a,alldraws=True):
                X=centered(zz,a[ii]);X-=U@(U.T@X)
                if np.linalg.matrix_rank(X,tol=1e-8)<2:return None
                W=np.linalg.pinv(X,rcond=1e-10)
                if alldraws:
                    b=(W@YY).reshape(2,*shape)
                else:
                    y=YY.reshape(-1,*shape)
                    b=W@(y[:,:,0]-y[:,:,1:].mean(2))
                return np.concatenate([b,b[0:1]-b[1:2]],axis=0)
            X=centered(zz,A[ii]);X-=U@(U.T@X)
            return solve,int(U.shape[1]),np.linalg.norm(X,axis=0).tolist()
        mask=np.ones(len(z),bool)
        solve,rank,norm=prepare(mask)
        all_=solve(A)
        if all_ is None:
            result['models'][label]={'status':'rank failure'};continue
        d=all_[:,:,0]-all_[:,:,1:].mean(2)
        # Block-deletion uncertainty on the same sample, all null draws retained.
        jack=[prepare(z.block.map(lambda q:q!=b).to_numpy())[0](A,False) for b in blocks if (z.block.map(lambda q:q==b)).sum()>3]
        j=np.array(jack) if jack and all(x is not None for x in jack) else None
        if j is not None:
            half=t.ppf(.975,len(j)-1)*j.std(0)*np.sqrt(len(j)-1)
        o={'rank_controls':rank,'alignment_residual_norm':norm,'fit':{}}
        for k,term in enumerate(terms):
            o['fit'][term]={}
            for g,name in enumerate(names):
                a=all_[k,g];null=a[1:];obs=a[0]
                o['fit'][term][name]=dict(observed=float(obs),null_mean=float(null.mean()),excess=float(d[k,g]),p_frequency=float((1+(null>=obs).sum())/len(a)),ci95=None if j is None else [float(d[k,g]-half[k,g]),float(d[k,g]+half[k,g])])
        if label in ['baseline','full_environment']:
            # Compare real direction vs rearranged railway direction on same grid axis/state/block.
            # Both observed and frequency-null expectation stay attached to each boundary.
            draws=[]
            for _ in range(perms):
                q=A.copy()
                for g in groups:q[g]=A[RNG.permutation(g)]
                b=solve(q,False)
                if b is not None:draws.append(b)
            if draws:
                ar=np.array(draws)
                for k,term in enumerate(terms):
                    for g,name in enumerate(names):
                        a=ar[:,k,g];o['fit'][term][name].update(p_orientation=float((1+(a>=d[k,g]).sum())/(len(a)+1)),orientation_mean=float(a.mean()),orientation_draws=len(a))
            o['leave_continent']={}
            for c in sorted(e.block.str[0].unique()):
                m=z.block.str[0].ne(c).to_numpy()
                b=prepare(m)[0](A,False)
                if b is not None:o['leave_continent'][c]=b.tolist()
        result['models'][label]=o
    return result
if __name__=='__main__':
    out={}
    for km,bg,control,label in [(1,5,ctl,'primary'),(1,20,ctl,'broad20'),(5,5,ctl,'rail5'),(1,5,CONTEXT,'simple_controls')]:
        r=analyze(km,bg,control);out[label]=r
        print('ENV_RESULT',label,json.dumps(r,allow_nan=False),flush=True)
    Path('directional_environment_results.json').write_text(json.dumps(out,indent=2,allow_nan=False))
