"""Run archived replay once and retain only aggregate boundary-level coefficients."""
import gzip,json
from pathlib import Path
from collections import defaultdict,Counter
import numpy as np
import reconstruct_hwi_dated_archive_aggregates as replay

frame=json.loads(gzip.decompress((replay.DOCS/'bbs_landscape_frame.json.gz').read_bytes()))['rows']
assert len(frame)==1611
traits={}
old_build=replay.build_traits
old_period=replay.rebuild_period
data={}
region=defaultdict(set)
for r in frame:
    region[tuple(r['block'])].update(map(tuple,r['edge']))

def build(a,m,taxa_path,h,report):
    import scan_world_railstatus_bird_avonet_guilds as av
    original=av.match
    def match(rows,names):
        groups,qa=original(rows,names)
        for row in rows:
            ids=names.get(av.norm(row['Species1']),[])
            if len(ids)==1 and set(groups.get(ids[0],())) & {'low_HWI','high_HWI'}:
                traits[ids[0]]=(float(row['Hand-Wing.Index']),row['Habitat'],row['Species1'],row['Primary.Lifestyle'],row['Trophic.Niche'],row['Family1'])
        return groups,qa
    av.match=match
    try:return old_build(a,m,taxa_path,h,report)
    finally:av.match=original

def collect(path,period,canonical,original,conditional,h,av,ch):
    full,gg,n=old_period(path,period,canonical,original,conditional,h,av,ch)
    assert len(traits)==9872
    cells=set().union(*region.values())
    data[period]={k:[part.intersection(traits) for part in full[k][4]] for k in cells if k in full}
    return full,gg,n

import pandas as pd,hashlib,zipfile
def compute():
    blob=Path('sheard.xlsx').read_bytes()
    assert hashlib.sha1(b'blob '+str(len(blob)).encode()+b'\0'+blob).hexdigest()=='50c244a773a5ba26193b3eb2e3d3495e32282111'
    look=defaultdict(set)
    for a,b,t in pd.read_excel('sheard.xlsx',sheet_name='speciesdata',keep_default_na=False)[['Species name','IUCN name','Territoriality']].itertuples(index=False,name=None):
        t=str(t).lower().strip()
        if t in ['strong','weak','none']:
            for n in (a,b):look[str(n).replace('_',' ').strip().casefold()].add(int(t=='strong'))
    with zipfile.ZipFile('frame.zip') as z:fr=json.loads(z.read('frozen_hwi_537_frame.json'))['years']['2023']
    built={(tuple(r['a']),tuple(r['b'])):r['mean_log1p_1000_times_original_2020_builtup_fraction'] for r in fr}
    edges=[tuple(map(tuple,r['edge'])) for r in frame if int(r['year'])==2023]
    blocks=[tuple(r['block']) for r in frame if int(r['year'])==2023]
    prior=data['2018_2022']
    # Historical urban affinity: mean within-block built residual at occupied pairs.
    hist=[set().union(*(set.union(*prior[c]) for c in e if c in prior)) for e in edges]
    index={j:i for i,j in enumerate(sorted(traits))}
    inc=np.zeros((len(edges),len(index)))
    for i,u in enumerate(hist):inc[i,[index[j] for j in u]]=1
    def residual(x):
        v=pd.Series(x);g=v.groupby(pd.Series(blocks))
        return (v-g.transform('mean')).values
    b=residual([built[e] for e in edges]);q=residual(np.log1p(inc.sum(1)))
    b-=q*(b@q)/(q@q)
    b/=b.std()
    total=b@inc;n=inc.sum(0)
    scores={}
    for e in edges:
        i=[k for k,p in enumerate(edges) if set(e)&set(p)]
        scores[e]=(total-b[i]@inc[i])/(n-inc[i].sum(0)+3)
    rows=[];seen=set();matched=set()
    for r in frame:
        yr=str(r['year']);e=tuple(map(tuple,r['edge']))
        parts=[]
        for l,t in zip(data[yr][e[0]],data[yr][e[1]][::-1]):
            ids=sorted(l|t);seen.update(ids)
            df=pd.DataFrame([traits[j] for j in ids],columns=['hwi','hab','name','life','diet','family'])
            df['y']=[int(j in l and j in t) for j in ids]
            df['terr']=[next(iter(v)) if len(v)==1 else np.nan for v in (look[str(a).casefold()] for a in df.name)]
            matched.update(j for j,v in zip(ids,df.terr) if np.isfinite(v))
            df['human']=(df.hab=='Human Modified').astype(float)
            df['urban']=[scores[e][index[j]] for j in ids]
            df['ground']=(df.life=='Terrestrial').astype(float)
            df['inverts']=(df.diet=='Invertivore').astype(float)
            df['low']=(df.hwi<21).astype(float)
            def diff(g):
                return g.y[g.low==1].mean()-g.y[g.low==0].mean()
            rec={'original':diff(df),'coverage':df.terr.notna().mean()}
            d=df.dropna(subset=['terr']).copy()
            rec['base']=diff(d)
            rec['human_rate']=d.human.mean()
            for tag,g in [('raw',df),('adj',d)]:
                x=g.hwi.to_numpy(float)
                u=(x-21)/10
                def basis(k):
                    return (np.maximum(x-k,0)**3-np.maximum(x-45,0)**3)/(45-k)/100
                B=np.column_stack([u,basis(10)-basis(26),basis(18)-basis(26)])
                Z=np.ones((len(x),1))
                if tag=='adj':
                    Z=np.column_stack([Z,pd.get_dummies(g[['terr','life','diet','urban','human']],dtype=float).to_numpy()])
                cuts=list(range(17,26))
                V=np.column_stack([B,g.y]+[(x<c).astype(float) for c in cuts])
                V-=Z@np.linalg.lstsq(Z,V,rcond=1e-9)[0]
                y=V[:,3]
                for i,c in enumerate(cuts):
                    a=V[:,4+i]
                    rec[tag+str(c)]=a@y/(a@a) if a@a>1e-7 else np.nan
                for name,M in [('line',V[:,:1]),('curve',V[:,:3]),('step',V[:,[0,1,2,8]]),('bend',np.column_stack([V[:,0],np.maximum(u,0)-Z@np.linalg.lstsq(Z,np.maximum(u,0),rcond=1e-9)[0]]))]:
                    beta,_,rank,sv=np.linalg.lstsq(M,y,rcond=1e-9)
                    for i,v in enumerate(beta):
                        rec[tag+name+str(i)]=v if rank==M.shape[1] else np.nan
                    rec[tag+name+'cond']=sv[0]/sv[-1] if rank==M.shape[1] else np.nan
            parts.append(rec)
        row={'edge':r['edge'],'year':r['year']}
        for k in parts[0]:
            v=[p[k] for p in parts]
            if np.isfinite(v).all():row[k]=float(min(v) if k.endswith('_min') else np.mean(v))
        assert abs(row['original']-r['photo_difference'])<1e-9
        rows.append(row)
    return dict(seen=len(seen),matched=len(matched),rows=rows)

if __name__=='__main__':
    replay.build_traits=build
    replay.rebuild_period=collect
    replay.main()
    Path('results/curves.json').write_text(json.dumps(compute(),allow_nan=False))
