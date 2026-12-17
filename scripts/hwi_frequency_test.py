"""Three-way interaction. Run from repository root, OPENBLAS_NUM_THREADS=1.
Arguments are avonet.csv, frozen 537 frame ZIP, frequency_slopes.json.
The first argument alone runs the independent North American check.
"""
from hwi_three_habitats import (np,pd,Path,sys,json,hashlib,read,key,panel,
                                checked,FRAME_SHA,retain,estimate,CONTEXT,CROSS)
from bbs_hwi_family_ecology_20261215 import presence
from collections import defaultdict

def bbs(traits):
    assert hashlib.sha256(traits.read_bytes()).hexdigest()=='a8f0e0c889a05485f306029433cd45068836324e2bc6cf5b1ed8e34417f3d5fe'
    hwi=pd.read_csv(traits).set_index('Species1')['Hand-Wing.Index'].to_dict()
    seen={}
    for row in read('bbs_cell_incidences.json.gz')['rows']:
        v=presence(row)
        seen[tuple(row['cell']),row['year']]={**v['low'],**v['high']}
    d=panel()
    blocks=defaultdict(set)
    for e,k in zip(d.edge,d.block):blocks[k].update(e)
    rows=[]
    for e,k,y in zip(d.edge,d.block,d.year):
        if not all((c,y) in seen for c in e):continue
        refs=[seen[c,y] for c in sorted(blocks[k]-set(e)) if (c,y) in seen]
        if len(refs)<4:continue
        a,b=[seen[c,y] for c in e]
        ids=sorted(set(a)|set(b))
        x=np.array([(hwi[n]-21)/10 for n in ids])
        # Same reference frequency for both outcomes, from other cells only.
        f=np.array([2*np.mean([r.get(n,0.) for r in refs])-1 for n in ids])
        X=np.column_stack([np.ones(len(x)),x,f,x*f])
        row=dict(edge=e,year=y,bbs_refs=len(refs))
        for name,all_routes in [('two',False),('all_routes',True)]:
            l,r=[np.array([v.get(n,0.) for n in ids]) for v in (a,b)]
            if all_routes:l,r=(l>0).astype(float),(r>0).astype(float)
            shared=l*r
            u=l+r-shared
            co,_,rank,_=np.linalg.lstsq(X*np.sqrt(u[:,None]),shared/np.sqrt(u),rcond=1e-9)
            if rank==4:row[name]=co[3]
        rows.append(row)
    z=retain(d.merge(pd.DataFrame(rows),on=['edge','year'],validate='1:1'),['two','all_routes'])
    z['all_minus_two']=z.all_routes-z.two
    return z

def wild(panel_data,ctl):
    # Null imposes equality of active and inactive coefficients within each year.
    # Rademacher multipliers are shared across all years in a spatial block.
    parts=[]
    for year,g in panel_data.groupby('year'):
        g=g.copy()
        g['sum_flags']=g[CROSS[0]]+g[CROSS[1]]
        g['contrast']=(g[CROSS[0]]-g[CROSS[1]])/2
        cols=[k for k in ctl if k not in CROSS]+['sum_flags','contrast','main']
        by=g.groupby('block')
        m=(g[cols]-by[cols].transform('mean')).to_numpy()/np.sqrt(by.year.transform('size').to_numpy()[:,None])
        c=m[:,:-2]
        x,y=(m[:,-2:]-c@np.linalg.lstsq(c,m[:,-2:],rcond=1e-10)[0]).T
        score=pd.Series(x*y/(x@x),index=g.index).groupby(g.block).sum()
        parts.append(score)
    v=pd.concat(parts,axis=1).mean(axis=1).to_numpy()
    sims=np.random.default_rng(20261217).choice([-1.,1.],(19999,len(v)))@v
    return dict(value=float(sum(v)),two_sided=float((1+np.sum(np.abs(sims)>=abs(sum(v))))/20000))

def main():
    check=bbs(Path(sys.argv[1]))
    result={'bbs':estimate(check,['two','all_routes','all_minus_two'],CONTEXT)}
    if len(sys.argv)>2:
        fr,=checked(Path(sys.argv[2]),FRAME_SHA,'frozen_hwi_537_frame.json')
        ctl=fr['model_fields']
        x=pd.DataFrame([dict(r,edge=(tuple(r['a']),tuple(r['b'])),year=int(y)) for y,rows in fr['years'].items() for r in rows])
        d=panel()
        d=d.merge(x[['edge','year','difference_jaccard']+[k for k in ctl if k not in d]],on=['edge','year'],validate='1:1')
        assert len(d)==1611 and np.allclose(d.photo_difference,-d.difference_jaccard)
        s=pd.DataFrame(json.loads(Path(sys.argv[3]).read_text()))
        s.edge=s.edge.map(key)
        n=d.groupby('block').edge.apply(lambda g:len(set(sum(g,())))-2)
        d=d.merge(s,on=['edge','year'],validate='1:1')
        assert len(d)==1551 and (d.block.map(n)==d.refs).all()
        p=retain(d[d.refs>=4],['main'])
        assert np.allclose(p.highfreq-p.lowfreq,p.main)
        result['design']={k:np.quantile(p[k],[0,.25,.5,.75,1]).tolist() for k in ['refs','zero_share','condition','species_count','prior_refs']}
        result['primary']=estimate(p,['main','lowfreq','highfreq','freq_slope','photo_difference'],ctl)
        result['wild']=wild(p,ctl)
        assert abs(result['wild']['value']-result['primary']['fit']['main']['value'])<1e-9
        result['simple']=estimate(p,['main'],CONTEXT)
        result['coexist']=estimate(p.assign(coexist=p[CROSS[0]]*p[CROSS[1]]),['main'],ctl+['coexist'])
        result['sensitivity']={}
        for k in ['other_years','prior','curved','detected','half','binary','Forest','nonforest','Shrubland','Grassland','Woodland']:
            if k not in p:continue
            m=retain(p if k!='prior' else p[p.prior_refs>=4],[k])
            result['sensitivity'][k]=estimate(m,['main',k],ctl)
        for i in [1,3,5,8]:
            result['sensitivity']['refs'+str(i)]=estimate(retain(d[d.refs>=i],['main']),['main'],ctl)
        result['drop_continent']={c:estimate(p[p.block.str[0]!=c],['main'],ctl) for c in sorted(p.block.str[0].unique())}
        pair=check.merge(p[['edge','year','main']],on=['edge','year'],validate='1:1')
        pair['two_minus_photo']=pair.two-pair.main
        pair['all_minus_photo']=pair.all_routes-pair.main
        result['matched']=estimate(pair,['main','two','all_routes','two_minus_photo','all_minus_photo'],CONTEXT)
    print(json.dumps(result,allow_nan=False,indent=2))
if __name__=='__main__':main()
