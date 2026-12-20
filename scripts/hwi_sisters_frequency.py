"""Same-sample check of frequency adjustment, using hwi_sisters inputs."""
from hwi_sisters import *
def paired_change(z):
    keys=['pair','block','year']
    z=z[z.groupby(keys).status.transform('nunique')>1]
    cols=CONTEXT+['mean_log_observers','diff_log_observers']+CROSS+['dfreq','sqdiff','y']
    X=(z[cols]-z.groupby(keys)[cols].transform('mean')).values*np.sqrt(z.w.to_numpy()[:,None])
    def diff(v):
        def slope(x):
            b=np.linalg.lstsq(x,v[:,-1],rcond=1e-9)[0]
            return b[-2]-b[-1]
        return slope(np.column_stack([v[:,-3:-1],v[:,:-3]]))-slope(v[:,:-3])
    delta=diff(X)
    out={'change':delta}
    for col in ['block','pair']:
        ix,names=pd.factorize(z[col])
        n=len(names)
        jack=np.array([diff(X[ix!=i]) for i in range(n)])
        margin=t.ppf(.975,n-1)*np.sqrt(n-1)*jack.std()
        out[col]=[delta-margin,delta+margin]
    return out
out={}
for name,m in [('cross',r.split==1),('ordered',r.gap>0)]:
    z=r[m&(r.refs>=4)].copy()
    out[name+'_change']=paired_change(z)
    # Only change the two frequency covariates to constants.
    out[name]=fit(z.assign(dfreq=0.,sqdiff=0.))
    out[name+'_strict']=fit(z[(z.hab==1)&(z.ratio<=2)&(z.dfreq.abs()<=.100001)].assign(dfreq=0.,sqdiff=0.))
print(json.dumps(out,allow_nan=False,default=int))
