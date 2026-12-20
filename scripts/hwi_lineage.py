"""Run OPENBLAS_NUM_THREADS=1 python scripts/hwi_lineage.py in the repo root."""
from hwi_nonlinear import *
from functools import lru_cache

fr,=checked(Path('github-actions-artifact-15469412617.zip'),FRAME_SHA,'frozen_hwi_537_frame.json')
ctl=fr['model_fields']
frame=pd.DataFrame([dict(r,year=int(y),edge=(tuple(r['a']),tuple(r['b']))) for y,rows in fr['years'].items() for r in rows])
base=panel()
d=base.merge(frame[['edge','year']+[k for k in ctl if k not in base]],on=['edge','year'],validate='1:1')
assert d.edge.equals(base.edge)
@lru_cache(64)
def weights(m):
    z=d[np.frombuffer(m,dtype=bool)]
    w=np.zeros(len(d))
    for _,g in z.groupby('year'):
        fields=[k for k in ctl if k not in CROSS]+CROSS
        by=g.groupby('block')
        s=np.sqrt(by.year.transform('size').values[:,None])
        a=(g[fields]-by[fields].transform('mean')).values/s
        c,x=a[:,:-2],a[:,-2:]
        x=x-c@np.linalg.lstsq(c,x,rcond=1e-10)[0]
        assert np.linalg.matrix_rank(x,tol=1e-8)==2
        w[g.index]=np.array([1.,-1.])@np.linalg.pinv(x)/s[:,0]/3
    return w

def complete(y):
    v=np.isfinite(y)
    return ~d.edge.isin(d.edge[~v]).to_numpy()

def collapse(x):return x.reshape(len(d),2,-1).mean(1)
def contrast(x):
    l,h,a,b=x.T
    with np.errstate(invalid='ignore'):return collapse(a/l-b/h)[:,0]

def analyze(data,k):
    names=data[k].tolist()
    n,low=data[k+'N'],data[k+'L']
    c=data[k+'Counts']
    total=c.sum(1)
    y=contrast(total)
    assert np.allclose(y,d.photo_difference)
    w=weights(complete(y).tobytes())
    assert abs(w@y-.02935851214921)<1e-9
    out=dict(groups=len(names),mixed=int(((low>0)&(low<n)).sum()),mixed_species=int(n[(low>0)&(low<n)].sum()))
    omissions=[]
    for i,name in enumerate(names):
        v=contrast(total-c[:,i])
        m=complete(v)
        a=weights(m.tobytes())
        omissions.append([name,int(n[i]),int(low[i]),int(m.sum()//3),a@y,a@np.nan_to_num(v)])
    out['omissions']=sorted(omissions,key=lambda r:r[-1]-r[-2])
    worst=out['omissions'][0][0]
    v=contrast(total-c[:,names.index(worst)])
    out['largest_drop']=fit(d.assign(before=y,after=v,change=v-y),['before','after','change'],ctl)
    l,h,a,b=np.moveaxis(c.astype(float),-1,0)
    den=(l*h)/np.maximum(1,l+h)
    num=(a*h-b*l)/np.maximum(1,l+h)
    def within(num,den):
        with np.errstate(invalid='ignore'):return collapse(num.sum(1)/den.sum(1))[:,0]
    v=within(num,den)
    equal=within(num/np.where(den>0,den,1),(den>0).astype(float))
    out['informative_groups']=int((den.sum(0)>0).sum())
    out['per_comparison']=np.quantile((den>0).sum(1),[0,.25,.5,.75,1]).tolist()
    out['within']=fit(d.assign(before=y,within=v,equal=equal,change=v-y),['before','within','equal','change'],ctl)
    if k=='family':
        # Alternate by descending within-comparison information without using outcomes.
        order=np.argsort(-den.sum(0),kind='stable')[:out['informative_groups']]
        split={}
        for label,j in [('A',order[::2]),('B',order[1::2])]:
            split[label]=within(num[:,j],den[:,j])
            out[label]=[names[i] for i in j]
        split['AminusB']=split['A']-split['B']
        out['split']=fit(d.assign(**split),list(split),ctl)
    z=d.assign(within=v)
    out['outside_NA']=fit(z[z.block.str[0]!='North America'],['within'],ctl)
    # Family/genus removals from the within-group estimate.
    rows=[]
    N,D=num.sum(1),den.sum(1)
    for i in np.flatnonzero(den.sum(0)>0):
        with np.errstate(invalid='ignore'):
            vv=collapse((N-num[:,i])/np.where(D-den[:,i]>1e-8,D-den[:,i],np.nan))[:,0]
        m=complete(vv)
        ww=weights(m.tobytes())
        rows.append([names[i],int(m.sum()//3),ww@np.nan_to_num(v),ww@np.nan_to_num(vv)])
    out['within_omissions']=sorted(rows,key=lambda x:x[-1]-x[-2])
    sims=data[k+'Shuffle']
    m=complete(sims.sum(1))
    draws=weights(m.tobytes())@np.nan_to_num(sims)
    obs=draws[0];null=draws[1:]
    out['shuffle']=dict(edges=int(m.sum()//3),observed=obs,mean=null.mean(),quantiles=np.quantile(null,[.025,.5,.975]).tolist(),
        p_upper=float((1+(null>=obs).sum())/1000),p_lower=float((1+(null<=obs).sum())/1000))
    cv=data[k+'Curves']
    cols=['curve0','curve1','curve2']
    z=d.copy()
    z[cols]=collapse(cv[:,:3])
    out['curve']=fit(z,cols,ctl)
    q=np.nanquantile(cv[:,3],.95)
    out['curve_trim']=fit(z[(cv[:,3].reshape(-1,2)<=q).all(1)],cols,ctl)
    return out

if __name__=='__main__':
    data=np.load('lineage.npz')
    assert np.array_equal(data['edges'],np.array(d.edge.tolist())) and np.array_equal(data['years'].astype(int),d.year)
    out={k:analyze(data,k) for k in ['family','genus']}
    out['sha256']=hashlib.sha256(Path('lineage.npz').read_bytes()).hexdigest()
    print(json.dumps(out,allow_nan=False))
