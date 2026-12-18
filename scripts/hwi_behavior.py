from hwi_three_habitats import panel,estimate,retain,key,checked,FRAME_SHA,CONTEXT,CROSS
from bbs_hwi_family_ecology_20261215 import read,presence
import pandas as pd,numpy as np,json,hashlib,sys
from pathlib import Path
from collections import defaultdict

def bbs():
    blob=Path('sheard.xlsx').read_bytes()
    assert hashlib.sha1(b'blob '+str(len(blob)).encode()+b'\0'+blob).hexdigest()=='50c244a773a5ba26193b3eb2e3d3495e32282111'
    look=defaultdict(set)
    for a,b,t in pd.read_excel('sheard.xlsx',sheet_name='speciesdata',keep_default_na=False)[['Species name','IUCN name','Territoriality']].itertuples(index=False,name=None):
        t=str(t).lower().strip()
        if t in ['strong','weak','none']:
            for n in (a,b):look[str(n).replace('_',' ').strip().casefold()].add(int(t=='strong'))
    assert hashlib.sha256(Path('avonet.csv').read_bytes()).hexdigest()=='a8f0e0c889a05485f306029433cd45068836324e2bc6cf5b1ed8e34417f3d5fe'
    av=pd.read_csv('avonet.csv').set_index('Species1')
    av['terr']=[next(iter(v)) if len(v)==1 else np.nan for v in (look[a.casefold()] for a in av.index)]
    av['human']=(av.Habitat=='Human Modified').astype(float)
    av['low']=(av['Hand-Wing.Index']<21).astype(float)
    av=av.rename(columns={'Trophic.Niche':'diet','Primary.Lifestyle':'life'})
    det={}
    for row in read('bbs_cell_incidences.json.gz')['rows']:
        v=presence(row)
        det[tuple(row['cell']),row['year']]={**v['low'],**v['high']}
    rows=[]
    for r in panel().itertuples():
        if not all((c,r.year) in det for c in r.edge):continue
        a,b=[det[c,r.year] for c in r.edge]
        ids=sorted(set(a)|set(b))
        d=av.loc[ids,['terr','human','low','diet','life']].copy()
        l,h=[np.array([p.get(j,0) for j in ids]) for p in (a,b)]
        d['weight']=l+h-l*h
        d['y']=l*h/d.weight
        d=d.dropna()
        def coef(cols):
            X=np.column_stack([np.ones(len(d)),pd.get_dummies(d[cols],dtype=float).values]) if cols else np.ones((len(d),1))
            w=np.sqrt(d.weight.values[:,None])
            z=d[['low','y']].values*w
            x,y=(z-X*w@np.linalg.lstsq(X*w,z,rcond=1e-9)[0]).T
            return x@y/(x@x) if x@x>1e-8 else np.nan
        rec=dict(edge=r.edge,year=r.year)
        for k,cols in [('base',[]),('territory',['terr']),('foraging',['life','diet']),('human',['human']),('combined',['human','life','diet','terr'])]:
            rec[k]=coef(cols)
        rows.append(rec)
    d=panel().merge(pd.DataFrame(rows),on=['edge','year'],validate='1:1')
    return retain(d,['base','territory','foraging','human','combined'])

def paired(d,cols,ctl,base='base'):
    z=retain(d,[base]+cols)
    for c in cols:z[c+'_change']=z[c]-z[base]
    return estimate(z,[base]+cols+[c+'_change' for c in cols],ctl)

def run():
    survey=bbs()
    scols=['territory','foraging','human','combined']
    out={'bbs':paired(survey,scols,CONTEXT)}
    if len(sys.argv)==1:return out
    assert hashlib.sha256(Path(sys.argv[1]).read_bytes()).hexdigest()=='b8f7b30948d0597fe9d0ac08f534fd1858b40024dd19960fd624c4f9471d8e56'
    data=json.loads(Path(sys.argv[1]).read_text())
    out['species']=[data['seen'],data['matched']]
    s=pd.DataFrame(data['rows'])
    s.edge=s.edge.map(key)
    f,=checked(Path('github-actions-artifact-15469412617.zip'),FRAME_SHA,'frozen_hwi_537_frame.json')
    ctl=f['model_fields']
    frame=pd.DataFrame([dict(r,year=int(y),edge=(tuple(r['a']),tuple(r['b']))) for y,rows in f['years'].items() for r in rows])
    d=panel().merge(s,on=['edge','year'],validate='1:1')
    d=d.merge(frame[['edge','year']+[k for k in ctl if k not in d]],on=['edge','year'],validate='1:1')
    assert len(d)==1611 and np.allclose(d.original,d.photo_difference)
    out['descriptive']={c:d[c].quantile([0,.5,1]).tolist() for c in ['coverage','human_rate']}
    cols=['original','territory','foraging','disturb','human','urban','joint']
    out['primary']=paired(d,cols,ctl)
    out['simple']=paired(d,cols,CONTEXT)
    out['family']=paired(d,['joint','family'],ctl)
    out['continuous']=paired(d,['continuous_joint'],ctl,'continuous')
    out['drop_continent']={c:paired(d[d.block.str[0]!=c],['joint'],ctl) for c in sorted(d.block.str[0].unique())}
    out['moderation']={}
    for k in ['terr','ground','inverts','human','urban']:
        for n in [1,3]:
            a,b=k+'_yes',k+'_no'
            z=d[(d[a+'_min']>=n)&(d[b+'_min']>=n)].copy()
            z['delta']=z[a]-z[b]
            z=retain(z,['delta'])
            out['moderation'][k+str(n)]=estimate(z,[a,b,'delta'],ctl)
            if k=='ground' and n==1:
                out['ground_simple']=estimate(z,[a,b,'delta'],CONTEXT)
                out['ground_drop']={c:estimate(z[z.block.str[0]!=c],['delta'],ctl) for c in sorted(z.block.str[0].unique())}
    sub=d.merge(survey[['edge','year']],on=['edge','year'])
    out['matched_photo']=paired(sub,['territory','foraging','human','joint'],CONTEXT)
    return out
if __name__=='__main__':print(json.dumps(run(),indent=2,allow_nan=False))
