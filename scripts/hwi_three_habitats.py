"""2026-12-17. Exploratory AVONET habitat partition of the published-in-repo nonforest contrast."""
import json,hashlib,itertools,sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t
from bbs_hwi_family_ecology_20261215 import read, key, support, CONTEXT,CROSS
from hwi_tree_context import panel
from analyze_hwi_reach_vegetation_prediction import read as checked, FRAME_SHA

H=['Shrubland','Grassland','Woodland']
COMB=list(itertools.combinations(H,2))
def retain(d,cols):
    sel=d.dropna(subset=cols)
    return sel[sel.groupby('edge').year.transform('size')==3].copy()

def build(row,bygroup):
    r=dict(edge=key(row['edge']),year=row['year'])
    for g,bins in bygroup.items():
        layers={'Forest':bins['Forest'],'Other':sum(v for k,v in bins.items() if k!='Forest')}
        layers.update({k:bins[k] for k in H})
        layers['Rest']=layers['Other']-sum(layers[k] for k in H)
        total=layers['Other']@np.array([1,1,-1])
        for k,v in layers.items():
            u=v@np.array([1,1,-1])
            assert (u>=-1e-8).all()
            r[k+'_'+g+'_min']=v[:,:2].min()
            r[k+'_'+g+'_u']=u.min()
            if u.min()>0:r[k+'_'+g]=np.mean(v[:,2]/u)
            if k not in ('Forest','Other') and total.min()>0:
                r[k+'_'+g+'_part']=np.mean(v[:,2]/total)
                r[k+'_'+g+'_weight']=np.mean(u/total)
    for k in ['Forest','Other',*H,'Rest']:
        r[k+'_min']=min(r[k+'_'+g+'_min'] for g in ['low','high'])
        r[k]=r.get(k+'_low',np.nan)-r.get(k+'_high',np.nan)
        if k in H+['Rest']:r[k+'_part']=r.get(k+'_low_part',np.nan)-r.get(k+'_high_part',np.nan)
    if np.isfinite(r['Other']):
        assert abs(sum(r[k+'_part'] for k in H+['Rest'])-r['Other'])<1e-10
    return r

def survey(path,draw=2):
    assert hashlib.sha256(path.read_bytes()).hexdigest()=='a8f0e0c889a05485f306029433cd45068836324e2bc6cf5b1ed8e34417f3d5fe'
    habitat=pd.read_csv(path).set_index('Species1').Habitat.to_dict()
    from math import comb
    det={}
    for r in read('bbs_cell_incidences.json.gz')['rows']:
        n=r['routes']
        amount=draw or n
        if n<amount:continue
        det[tuple(r['cell']),r['year']]={g:{k:1-comb(n-v,amount)/comb(n,amount) for k,v in r[g].items()} for g in ('low','high')}
    out=[]
    for row in panel().to_dict('records'):
        if not all((c,row['year']) in det for c in row['edge']):continue
        a,b=[det[c,row['year']] for c in row['edge']]
        bins={}
        for g in ['low','high']:
            bins[g]={k:np.zeros((1,3)) for k in ['Forest',*H,'Rest']}
            for s in set(a[g])|set(b[g]):
                h=habitat[s]
                assert pd.notna(h)
                x,y=a[g].get(s,0),b[g].get(s,0)
                bins[g][h if h in bins[g] else 'Rest'][0]+=[x,y,x*y]
        out.append(build(row,bins))
    return panel().merge(pd.DataFrame(out),on=['edge','year'],validate='1:1')

def photo(path,old):
    rows=[]
    prior={(key(r['edge']),r['year']):r for r in json.loads(old.read_text())}
    for row in json.loads(path.read_text()):
        v=build(row,{g:{k:np.array(z,float) for k,z in row[g].items()} for g in ['low','high']})
        reference=prior[v['edge'],v['year']]
        for k in ['Forest','Other']:
            for g in ['low','high']:
                col=k+'_'+g
                assert v[col+'_min']==reference[col.lower()+'_min']
                if v[col+'_min']>0:assert abs(v[col]-reference[col.lower()])<1e-12
        rows.append(v)
    assert len(rows)==1611
    return panel().merge(pd.DataFrame(rows),on=['edge','year'],validate='1:1')

def estimate(d,targets,ctl):
    if not len(d):return {'edges':0}
    counts=support(d)
    d=d.sort_values(['year','edge'])
    out={'support':counts}
    blocks=[k for k,n in d[d.year==2023].groupby('block').size().items() if n>1]
    out['gate20']=min(counts['varying_crossing_blocks'].values())>=20
    if len(blocks)<4 or min(counts['varying_crossing_blocks'].values())<2:return out
    cols=[x for x in ctl if x not in CROSS]+CROSS+targets
    arrays=[]
    for _,s in d.groupby('year'):
        g=s.groupby('block')
        m=(s[cols]-g[cols].transform('mean')).to_numpy()/np.sqrt(g.year.transform('size').values[:,None])
        ix=s.block.map({b:i for i,b in enumerate(blocks)}).fillna(-1).to_numpy()
        arrays.append((ix,m))
    def solve(omit):
        vals=[]
        for ix,m in arrays:
            mat=m[ix!=omit]
            c=mat[:,:-len(targets)-2]
            z=mat[:,-len(targets)-2:]
            z=z-c@np.linalg.lstsq(c,z,rcond=1e-10)[0]
            if np.linalg.matrix_rank(z[:,:2],tol=1e-8)<2 or len(mat)-np.linalg.matrix_rank(c)-len(blocks)<3:return None
            b=np.linalg.lstsq(z[:,:2],z[:,2:],rcond=1e-10)[0]
            vals.append(b[0]-b[1])
        return np.array(vals)
    annual=solve(-2)
    if annual is None:return out
    means=annual.mean(0)
    js=[solve(i) for i in range(len(blocks))]
    if any(x is None for x in js):return out
    jack=np.stack(js).mean(1)
    se=np.sqrt((len(blocks)-1)*np.mean((jack-jack.mean(0))**2,axis=0))
    margin=t.ppf(.975,len(blocks)-1)*se
    out['fit']={}
    for j,k in enumerate(targets):
        out['fit'][k]=dict(value=means[j],ci=[means[j]-margin[j],means[j]+margin[j]],
            annual=annual[:,j].tolist(),omit=[jack[:,j].min(),jack[:,j].max()],
            p=float(2*t.sf(abs(means[j]/se[j]),len(blocks)-1)) if se[j]>0 else 1.)
    return out

def holm(rows):
    ordered=sorted([r for r in rows if r is not None],key=lambda r:r['p'])
    adj=0
    for i,r in enumerate(ordered):
        adj=max(adj,min(1,(len(rows)-i)*r['p']))
        r['holm3']=adj

def habitat_tests(d,ctl):
    out={}
    pairs=[]
    for j,k in COMB:
        d[j+'-'+k]=d[j]-d[k]
        pairs.append(j+'-'+k)
    for label,threshold in [('each1',1),('each3',3),('union',0)]:
        tests={}
        for ks in [[h] for h in H]+[H]:
            w=retain(d[(d[[k+'_min' for k in ks]]>=threshold).all(axis=1)],ks)
            tests['common' if len(ks)>1 else ks[0]]=estimate(w,ks+(pairs if len(ks)>1 else [ks[0]+'_low',ks[0]+'_high']),ctl)
        holm([tests[h].get('fit',{}).get(h) for h in H])
        for group in (H,pairs):holm([tests['common'].get('fit',{}).get(h) for h in group])
        out[label]=tests
    return out

def partition(d,ctl):
    cols=['Other','Forest']+[k+suffix for k in H+['Rest'] for suffix in ('_part','_low_part','_high_part','_low_weight','_high_weight')]
    contrasts=[]
    for a,b in COMB:
        name=a+'-'+b
        d[name]=d[a+'_part']-d[b+'_part']
        contrasts.append(name)
    ans=estimate(d,cols+contrasts,ctl)
    f=ans['fit']
    holm([f[h+'_part'] for h in H])
    holm([f[h] for h in contrasts])
    assert abs(sum(f[h+'_part']['value'] for h in H+['Rest'])-f['Other']['value'])<1e-9
    return ans

def compare(d,e,targets):
    common=d[['edge','year']+targets].merge(e,on=['edge','year'],suffixes=('_a','_b'),validate='1:1')
    cols=[]
    for k in targets:
        common[k+'_change']=common[k+'_b']-common[k+'_a']
        cols.extend(k+s for s in ['_a','_b','_change'])
    return estimate(retain(common,cols),cols,CONTEXT)

def main():
    trait=Path(sys.argv[1])
    b=survey(trait)
    b0=retain(b,['Forest','Other'])
    routes=survey(trait,0)
    targets=['Forest','Other']+[h+'_part' for h in H+['Rest']]
    out={'bbs':partition(b0,CONTEXT),'bbs_all_routes_minus_two':compare(b0,routes,targets)}
    assert abs(out['bbs']['fit']['Forest']['value']-.1178)<.00005
    diagnostic=['Forest','Forest_low','Forest_high','Other']
    counts={(tuple(r['cell']),r['year']):r['routes'] for r in read('bbs_cell_incidences.json.gz')['rows']}
    observed=[counts[c,y] for e,y in zip(b0.edge,b0.year) for c in e]
    out['route_quantiles_endpoint_years']=np.quantile(observed,[0,.25,.5,.75,1]).tolist()
    for dataset in [b0,routes]:
        pair=np.array([[np.log(counts[c,y]) for c in e] for e,y in zip(dataset.edge,dataset.year)])
        dataset['log_routes']=pair.mean(1)
        dataset['gap_routes']=np.abs(pair[:,0]-pair[:,1])
    out['two_route_controls']=estimate(b0,diagnostic,CONTEXT+['log_routes','gap_routes'])
    out['all_route_controls']=estimate(retain(routes,diagnostic),diagnostic,CONTEXT+['log_routes','gap_routes'])
    out['one_minus_two']=compare(b0,survey(trait,1),diagnostic)
    out['all_minus_two']=compare(b0,routes,diagnostic)
    for n in (3,4):
        deeper=survey(trait,n)
        out[str(n)+'_minus_two']=compare(b0,deeper,diagnostic)
    if len(sys.argv)>2:
        frame,=checked(Path(sys.argv[2]),FRAME_SHA,'frozen_hwi_537_frame.json')
        ctl=frame['model_fields']
        x=pd.DataFrame([dict(r,edge=(tuple(r['a']),tuple(r['b'])),year=int(y)) for y,rows in frame['years'].items() for r in rows])
        d=photo(Path(sys.argv[3]),Path(sys.argv[4]))
        d=d.merge(x[['edge','year','difference_jaccard']+[k for k in ctl if k not in d]],on=['edge','year'],validate='1:1')
        assert len(d)==1611 and np.allclose(d.photo_difference,-d.difference_jaccard)
        base=retain(d[(d.Forest_min>=1)&(d.Other_min>=1)],['Other','Forest'])
        assert len(base)==1497
        out['photo']=partition(base,ctl)
        assert abs(out['photo']['fit']['Other']['value']-.0507)<.00005
        out['photo_reduced']=partition(base,CONTEXT)
        out['photo_joint']=partition(base.assign(both=base[CROSS[0]]*base[CROSS[1]]),ctl+['both'])
        out['within']=habitat_tests(d,ctl)
        out['paired_contributions_bbs_minus_photo']=compare(base,b0,targets)
        out['paired_all_minus_photo']=compare(base,routes,diagnostic)
        out['paired_two_minus_photo']=compare(base,b0,diagnostic)
        out['paired_within_bbs_minus_photo']={}
        for h in H:
            out['paired_within_bbs_minus_photo'][h]=compare(d[d[h+'_min']>=1],b,[h])
        out['continent_omission']={}
        for c in sorted(base.block.str[0].unique()):
            out['continent_omission'][c]=estimate(base[base.block.str[0]!=c],targets,ctl)
        for minimum in [3,5]:
            w=retain(base[(base.Forest_min>=minimum)&(base.Other_min>=minimum)],targets)
            out['min'+str(minimum)]=partition(w,ctl)
    print(json.dumps(out,indent=2,allow_nan=False))
if __name__=='__main__':main()
