"""Run at repo root with curves.json and frozen frame zip. OPENBLAS_NUM_THREADS=1."""
from hwi_three_habitats import panel,checked,FRAME_SHA,key,retain,CROSS,CONTEXT,support
from pathlib import Path
import numpy as np,pandas as pd,json,hashlib
from scipy.stats import f,t

def basis(x):
    def h(k):return (max(x-k,0)**3-max(x-45,0)**3)/(45-k)/100
    return np.array([(x-21)/10,h(10)-h(26),h(18)-h(26)])

def fit(d,cols,ctl):
    d=retain(d,cols)
    out=dict(support=support(d))
    blocks=[b for b,n in d[d.year==2023].groupby('block').size().items() if n>1]
    arrays=[]
    for _,g in d.groupby('year'):
        fields=[k for k in ctl if k not in CROSS]+CROSS+cols
        by=g.groupby('block')
        mat=(g[fields]-by[fields].transform('mean')).values/np.sqrt(by.year.transform('size').values[:,None])
        arrays.append((mat,g.block.map({b:i for i,b in enumerate(blocks)}).fillna(-1).values))
    def solve(i):
        co=[]
        for mat,ix in arrays:
            a=mat[ix!=i]
            c,z=a[:,:-len(cols)-2],a[:,-len(cols)-2:]
            z=z-c@np.linalg.lstsq(c,z,rcond=1e-10)[0]
            v,_,rank,_=np.linalg.lstsq(z[:,:2],z[:,2:],rcond=1e-10)
            assert rank==2
            co.append(v[0]-v[1])
        return np.array(co)
    annual=solve(-2)
    n=len(blocks)
    jack=np.stack([solve(i).mean(0) for i in range(n)])
    cov=np.atleast_2d(np.cov(jack.T))*(n-1)**2/n
    mean=annual.mean(0)
    def test(x):
        mu=x@mean
        se=np.sqrt(x@cov@x)
        w=se*t.ppf(.975,n-1)
        return dict(value=mu,ci=[mu-w,mu+w],p=2*t.sf(abs(mu/se),n-1) if se else None,annual=(annual@x).tolist())
    eye=np.eye(len(cols))
    out['fit']={c:test(e) for c,e in zip(cols,eye)}
    if 'curve0' in cols:
        B=eye[[cols.index('curve'+str(i)) for i in range(3)]]
        for k in (2,3):
            A=B[-k:]
            v=A@mean
            F=v@np.linalg.solve(A@cov@A.T,v)/k
            out['nonlinear' if k==2 else 'overall']=dict(F=F,p=f.sf(F,k,n-1),df=[k,n-1])
        out['grid']=[list(test((basis(x)-basis(21))@B)['ci']) for x in range(10,46)]
        out['vs21']={x:test((basis(x)-basis(21))@B) for x in [10,15,18,24,27,30,35,40,45]}
    if '17' in cols:
        order=sorted([str(x) for x in range(17,26)],key=lambda c:out['fit'][c]['p'])
        adj=0
        for i,c in enumerate(order):
            adj=max(adj,min(1.,(9-i)*out['fit'][c]['p']))
            out['fit'][c]['holm']=adj
        out['peak']=test(eye[cols.index('21')]-.5*(eye[cols.index('20')]+eye[cols.index('22')]))
    return out

def run():
    raw=Path('curves.json').read_bytes()
    data=json.loads(raw)
    out=dict(sha=hashlib.sha256(raw).hexdigest(),species=[data['seen'],data['matched']])
    fr,=checked(Path('github-actions-artifact-15469412617.zip'),FRAME_SHA,'frozen_hwi_537_frame.json')
    ctl=fr['model_fields']
    frame=pd.DataFrame([dict(r,year=int(y),edge=(tuple(r['a']),tuple(r['b']))) for y,rows in fr['years'].items() for r in rows])
    d=panel()
    d=d.merge(frame[['edge','year']+[k for k in ctl if k not in d]],on=['edge','year'],validate='1:1')
    r=pd.DataFrame(data['rows'])
    r.edge=r.edge.map(key)
    d=d.merge(r,on=['edge','year'],validate='1:1')
    assert len(d)==1611 and np.allclose(d.raw21,d.photo_difference)
    for tag in ['raw','adj']:
        z=d.rename(columns={c:c[len(tag):] for c in d if c.startswith(tag)})
        curve=['curve0','curve1','curve2']
        cuts=list(map(str,range(17,26)))
        cols=curve+['line0','step3','bend1']+cuts
        a=out[tag]={}
        a['primary']=fit(z,cols,ctl)
        a['separate']= {k:fit(z,v,ctl) for k,v in [('curve',curve),('cuts',cuts),('21',['21']),('step',['step3']),('bend',['bend1'])]}
        a['simple']=fit(z,cols,CONTEXT)
        a['condition']=z.curvecond.quantile([.5,.95,1]).tolist()
        a['trim']=fit(z[z.curvecond<=z.curvecond.quantile(.95)],curve,ctl)
        a['drop']={}
        a['full_drop']={}
        a['full_simple']=fit(z,curve,CONTEXT)
        for c in sorted(z.block.str[0].unique()):
            a['full_drop'][c]=fit(z[z.block.str[0]!=c],curve,ctl)['nonlinear']
            s=fit(z[z.block.str[0]!=c],cols,ctl)
            a['drop'][c]=dict(nonlinear=s['nonlinear'],cut=s['fit']['21'],step=s['fit']['step3'])
    assert abs(out['raw']['separate']['21']['fit']['21']['value']-.02935851214921052)<1e-8
    assert abs(out['adj']['separate']['21']['fit']['21']['value']-.03370250487121214)<1e-8
    return out
if __name__=='__main__':print(json.dumps(run(),indent=2,allow_nan=False))
