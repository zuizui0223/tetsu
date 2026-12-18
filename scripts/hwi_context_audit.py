"""Run with OPENBLAS_NUM_THREADS=1, arguments: avonet.csv, frame zip, vegetation zip, optional forest_rows.json."""
from hwi_tree_context import panel, bbs, differences, CROSS, CONTEXT, support, Path, sys, json, np, pd
from analyze_hwi_reach_vegetation_prediction import read, FRAME_SHA, MEAS_SHA
from scipy.stats import t

def audit(d,ys,controls,variable,exclusive=False,joint=False):
    d=d.copy()
    a,i=CROSS
    t0=d[d.year==2023]
    q=t0[variable].quantile([.25,.75]).values
    assert q[1]>q[0]
    d['z']=(d[variable]-q[0])/(q[1]-q[0])
    groups=t0.groupby('block')
    out=dict(support=support(d),quartiles=q.tolist(),
             paired_blocks=sum(bool((g[a]>g[i]).any() and (g[i]>g[a]).any()) for _,g in groups))
    ctl=list(dict.fromkeys([k for k in controls if k not in CROSS]+[variable]))
    d['ax']=d[a]*d.z
    d['ix']=d[i]*d.z
    if joint:
        d['both']=d[a]*d[i]
        d['bothx']=d.both*d.z
        ctl+=['both','bothx']
    if exclusive:
        d=d[d[a]!=d[i]].copy()
        out['exclusive_support']=support(d)
    fields=[a,'ax'] if exclusive else [a,i,'ax','ix']
    def solve(x):
        yearly=[]
        for year,s in x.groupby('year'):
            g=s.groupby('block')
            keys=ctl+fields+ys
            m=(s[keys]-g[keys].transform('mean')).to_numpy()/np.sqrt(g.year.transform('size').values[:,None])
            c=m[:,:len(ctl)]
            other=m[:,len(ctl):]
            y=other-c@np.linalg.lstsq(c,other,rcond=1e-10)[0]
            b,_,rank,_=np.linalg.lstsq(y[:,:len(fields)],y[:,len(fields):],rcond=1e-10)
            if rank!=len(fields):return None
            v,w=b if exclusive else (b[0]-b[1],b[2]-b[3])
            yearly.append(np.stack([v,v+w,w]))
        return np.stack(yearly)
    annual=solve(d)
    if annual is None:return out
    mu=annual.mean(0)
    blocks=[b for b,n in d[d.year==2023].groupby('block').size().items() if n>1]
    loo=[solve(d[d.block.map(lambda x:x!=b)]) for b in blocks]
    if any(v is None for v in loo) or len(loo)<4:return out
    v=np.stack(loo).mean(1)
    delta=np.sqrt((len(v)-1)*np.mean((v-v.mean(0))**2,axis=0))*t.ppf(.975,len(v)-1)
    out['results']={y:dict(q1_q3_change=np.stack([mu,mu-delta,mu+delta],axis=2)[:,k].tolist(),
           annual_change=annual[:,2,k].tolist(),omit_change=[min(v[:,2,k]),max(v[:,2,k])]) for k,y in enumerate(ys)}
    return out

def constant(d,targets,fields):
    from bbs_hwi_family_ecology_20261215 import estimate
    def calc(df):
        out=[]
        for y,g in df.groupby('year'):
            v=estimate(g,[k for k in fields if k not in CROSS],CROSS,targets)
            assert v is not None
            out.append(v[0]-v[1])
        return np.array(out)
    a=calc(d)
    mu=a.mean(0)
    blocks=[k for k,n in d[d.year==2023].groupby('block').size().items() if n>1]
    jack=np.stack([calc(d[d.block.map(lambda x:x!=b)]).mean(0) for b in blocks])
    delta=np.sqrt((len(jack)-1)*np.mean((jack-jack.mean(0))**2,axis=0))*t.ppf(.975,len(jack)-1)
    return dict(support=support(d),results={k:dict(estimate_interval=[mu[i],mu[i]-delta[i],mu[i]+delta[i]],
        annual=a[:,i].tolist(),omission_range=[min(jack[:,i]),max(jack[:,i])]) for i,k in enumerate(targets)})

def main():
    f,=read(Path(sys.argv[2]),FRAME_SHA,'frozen_hwi_537_frame.json')
    m,=read(Path(sys.argv[3]),MEAS_SHA,'hwi_vegetation_measurement.json')
    d=panel()
    x=pd.DataFrame([dict(r,edge=(tuple(r['a']),tuple(r['b'])),year=int(y)) for y,rows in f['years'].items() for r in rows])
    d=d.merge(x[['edge','year','difference_jaccard']+[c for c in f['model_fields'] if c not in d]],on=['edge','year'],validate='1:1')
    assert len(d)==1611 and np.allclose(d.photo_difference,-d.difference_jaccard)
    veg=[]
    for r in m['rows']:
        if not r['measurement_complete']:continue
        windows=r['windows']
        assert len(windows)==9 and all(w['valid_fraction']==1 for w in windows)
        row=dict(edge=(tuple(r['a']),tuple(r['b'])))
        for label,field in [('woody','cover_fraction'),('span','spanning_area_fraction')]:
            row[label]=np.mean([w['metrics']['woody'][field] for w in windows])
            assert abs(row[label]-r['measurement']['woody'][field])<1e-10
        veg.append(row)
    v=d.merge(pd.DataFrame(veg),on='edge',validate='m:1')
    assert len(v)==529*3
    tree='mean_tree_consensus_fullcell'
    ctl=f['model_fields']
    ys=['photo_difference','photo_low','photo_high']
    ans={'global':audit(d,ys,ctl,tree),'global_joint':audit(d,ys,ctl,tree,joint=True),
         'global_exclusive':audit(d,ys,CONTEXT,tree,exclusive=True),
         'woody':audit(v,ys,ctl,'woody'),'span':audit(v,ys,ctl+['woody'],'span')}
    ans['exclusive_full']=audit(d,ys,ctl,tree,exclusive=True)
    ans['all_simple']=audit(d,ys,CONTEXT,tree)
    ans['exclusive_joint_simple']=audit(d,ys,CONTEXT,tree,joint=True)
    b=differences(bbs(panel(),Path(sys.argv[1])))
    b['all']=b.all_low-b.all_high
    for label,w in [('bbs',b),('bbs_joint',b)]:
        ans[label]=audit(w,['forest','other','interaction','all','photo_difference'],CONTEXT,tree,joint=label.endswith('joint'))
    if len(sys.argv)>5:
        import zipfile
        with zipfile.ZipFile(sys.argv[5]) as archive:
            assert archive.testzip() is None
            measurements=json.loads(archive.read('hwi_vegetation_measurement.json'))
        assert measurements['frame_sha256']==FRAME_SHA
        rows=[]
        for r in measurements['rows']:
            if not r['measurement_complete']:continue
            z=[w['metrics']['woody'] for w in r['windows']]
            assert len(z)==9
            rows.append(dict(edge=(tuple(r['a']),tuple(r['b'])),
                density=np.mean([w['edge_km_per_km2'] for w in z]),
                replay=np.mean([w['cover_fraction'] for w in z])))
        z=v.merge(pd.DataFrame(rows),on='edge',validate='m:1')
        assert np.allclose(z.replay,z.woody)
        z['woody2']=z.woody**2
        ans['edge_density']=audit(z,ys,ctl+['woody','woody2'],'density')
        ans['edge_density_joint']=audit(z,ys,ctl+['woody','woody2'],'density',joint=True)
        bb=b.merge(z[['edge','year','density','woody','woody2']],on=['edge','year'],validate='1:1')
        ans['bbs_density']=audit(bb,['forest','other','interaction','all'],CONTEXT+['woody','woody2'],'density')
    if len(sys.argv)>4 and sys.argv[4]!='-': 
        r=pd.DataFrame(json.loads(Path(sys.argv[4]).read_text()))
        r.edge=r.edge.map(lambda e:tuple(map(tuple,e)))
        p=d.merge(r,on=['edge','year'],validate='1:1')
        assert len(p)==1611
        for threshold in (1,3,5):
            w=differences(p[p.filter(regex='_min$').min(axis=1)>=threshold].copy())
            if len(w)>=150:
                if len(sys.argv)>5:
                    joined=w.merge(z[['edge','year','density','woody','woody2']],on=['edge','year'],validate='1:1')
                    ans['forest_edge'+str(threshold)]=audit(joined,['forest','other','interaction'],ctl+['woody','woody2'],'density')
                ans['forest'+str(threshold)]=audit(w,['forest','other','interaction','photo_difference'],ctl,tree)
                targets=['forest','other','interaction','photo_difference','forest_low','forest_high','other_low','other_high']
                ans['constant'+str(threshold)]=constant(w,targets,ctl)
                ans['joint'+str(threshold)]=constant(w.assign(both=w[CROSS[0]]*w[CROSS[1]]),targets,ctl+['both'])
                if threshold==1:
                    paired=w[['edge','year','forest','other','interaction']].merge(
                        b,on=['edge','year'],suffixes=('_photo','_bbs'),validate='1:1')
                    keys=[]
                    for g in ['forest','other','interaction']:
                        paired[g+'_diff']=paired[g+'_bbs']-paired[g+'_photo']
                        keys.extend([g+'_'+v for v in ('bbs','photo','diff')])
                    ans['paired']=constant(paired,keys,CONTEXT+CROSS)
    print(json.dumps(ans,allow_nan=False,indent=2))
if __name__=='__main__':main()
