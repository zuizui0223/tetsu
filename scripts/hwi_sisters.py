"""Run at repository root with sisters.npz and the original frozen frame."""
from hwi_lineage import d,CROSS,CONTEXT
import json,hashlib
import numpy as np
import pandas as pd
from pathlib import Path
from scipy.stats import t
data=np.load("sisters.npz")
trees=data["trees"].tolist()
assert len(trees)==20
meta=pd.DataFrame(data["meta"],columns=["mask","exact","split","hab","ratio","gap"])
r=pd.DataFrame(data["rows"],columns=["pair","row","n","y","refs","low","high"])
assert r.y.abs().max()<=1 and r.n.isin([1,2]).all()
r["dfreq"]=r.low-r.high
r["sqdiff"]=r.low**2-r.high**2
r=r.join(meta,on="pair").join(d,on="row")
r["continent"]=r.block.str[0]
r["status"]=2*r[CROSS[0]]+r[CROSS[1]]
r["w"]=r["mask"].map(lambda x:int(x).bit_count()/20)
r["exactw"]=r.exact.map(lambda x:int(x).bit_count()/20)
def summary(z):
    return dict(rows=len(z),pairs=z.pair.nunique(),edges=z.edge.nunique(),blocks=z.block.nunique(),
                status=[int((z.status==i).sum()) for i in range(4)],continents=z.continent.value_counts().to_dict())
def fit(z,controls=True,annual=True,jack=True):
    z=z.copy()
    out=dict(available=summary(z))
    strata=['pair','block']+(['year'] if annual else [])
    z=z[z.groupby(strata).status.transform('nunique')>1].copy()
    out['support']=summary(z)
    if not len(z):return out
    out['contrasts']=len(z)-z.groupby(strata).ngroups
    out['exclusive_strata']=int((z.groupby(strata).status.apply(lambda v:{1.,2.}<=set(v))).sum())
    counts=z.groupby(strata)[CROSS].transform('nunique')
    out['varying_blocks']=[z[counts[c]>1].block.nunique() for c in CROSS]
    if not min(out['varying_blocks']):return out
    cov=CONTEXT+['mean_log_observers','diff_log_observers'] if controls else []
    if (z.refs>=4).all():cov+=['dfreq','sqdiff']
    if not annual:
        for y in [2024,2025]:
            z[str(y)]=(z.year==y).astype(float)
            cov.append(str(y))
    cols=cov+CROSS+['y']
    # Weight each distinct pair by its frequency of occurrence among trees.
    vals=z[cols]-z.groupby(strata)[cols].transform('mean')
    a=vals.values*np.sqrt(z.w.to_numpy()[:,None])
    def solve(m):
        c,v=m[:,:-3],m[:,-3:]
        q=v-c@np.linalg.lstsq(c,v,rcond=1e-9)[0]
        if np.linalg.matrix_rank(q[:,:2],tol=1e-8)!=2 or len(m)-len(cols)<1:return None
        b=np.linalg.lstsq(q[:,:2],q[:,2],rcond=1e-9)[0]
        return float(b[0]-b[1])
    out['residual_df']=int(out['contrasts']-np.linalg.matrix_rank(a[:,:-1]))
    if out['residual_df']<3:return out
    mu=solve(a)
    if mu is None:return out
    out['estimate']=mu
    if jack:
        for key in ['block','pair']:
            ix,names=pd.factorize(z[key])
            n=len(names)
            if n<3:continue
            samples=[solve(a[ix!=i]) for i in range(n)]
            if None in samples:continue
            se=float(np.std(samples)*np.sqrt(n-1))
            delta=se*t.ppf(.975,n-1)
            out[key]=dict(loo=[min(samples),max(samples)],se=se,ci=[mu-delta,mu+delta])
    return out

def exclusive(z):
    s=z[z.status.isin([1,2])].groupby(['pair','block','year','status']).y.mean()
    if not len(s):return {}
    m=s.unstack().dropna()
    if len(m.columns)<2 or not len(m):return dict(strata=0)
    v=m[2]-m[1]
    return dict(strata=len(v),pairs=v.index.get_level_values('pair').nunique(),blocks=v.index.get_level_values('block').nunique(),mean=float(v.mean()))
def main():
    out=dict(sha=hashlib.sha256(Path('sisters.npz').read_bytes()).hexdigest(),tree_union=len(meta),
             missing_range=int(meta.ratio.isna().sum()),cross21=int(meta.split.sum()))
    region=r.refs>=4
    habitat=r.hab==1
    area=r.ratio<=2
    freq=r.dfreq.abs()<=.100001
    strict=region&habitat&area&freq
    for label,base in [('cross',r.split==1),('ordered',r.gap>0)]:
        a=out[label]={}
        for name,m in [('all',base),('ref',region),('habitat',region&habitat),('range',region&habitat&area),('strict',strict),
                       ('loose',region&habitat&(r.ratio<=4)&(r.dfreq.abs()<=.200001)),('strict_full_tree',strict&(r.exactw>0)),
                       ('ref_full_tree',region&(r.exactw>0)),('stable',region&(r.w>=.5)),('outsideNA',region&(r.continent!='North America'))]:
            z=r[base&m].copy()
            if name.endswith('full_tree'):z.w=z.exactw
            a[name]=fit(z)
            if name in ['strict','ref','all']:
                a[name+'_simple']=fit(z,False)
                a[name+'_pool']=fit(z,annual=False)
                a[name+'_exclusive']=exclusive(z)
        for name,m in [('ref',region),('strict',strict)]:
            a[name+'_trees']={}
            for i,tree in enumerate(trees):
                z=r[base&m&((r['mask'].astype(int)&(1<<i))>0)].copy()
                z.w=1.
                a[name+'_trees'][tree]=fit(z,jack=False)
    print(json.dumps(out,allow_nan=False,default=int))
if __name__=='__main__':main()
