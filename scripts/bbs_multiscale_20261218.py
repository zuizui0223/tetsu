"""Exploratory BBS diagnosis. Run from repo root with pinned avonet.csv as argv[1]."""
from hwi_frequency_test import (np,pd,Path,sys,json,hashlib,read,panel,retain,estimate,CONTEXT,CROSS,presence,defaultdict)


def solve():
    src=Path(sys.argv[1])
    assert hashlib.sha256(src.read_bytes()).hexdigest()=='a8f0e0c889a05485f306029433cd45068836324e2bc6cf5b1ed8e34417f3d5fe'
    raw=read('bbs_cell_incidences.json.gz')['rows']
    names=sorted({s for r in raw for g in ('low','high') for s in r[g]})
    traits=pd.read_csv(src).set_index('Species1').loc[names]
    h=(traits['Hand-Wing.Index'].values-21)/10
    area=np.log10(traits['Range.Size'].values)-6.5
    assert np.isfinite(area).all() and len(names)==420
    forest=traits.Habitat.eq('Forest').values
    prop={};prob={};nr={}
    for r in raw:
        k=tuple(r['cell']),r['year']
        nr[k]=r['routes']
        inc={**r['low'],**r['high']}
        p=presence(r)
        prop[k]=np.array([inc.get(s,0)/nr[k] for s in names])
        prob[k]=np.array([{**p['low'],**p['high']}.get(s,0) for s in names])
    d=panel();blocks=defaultdict(set)
    for e,k in zip(d.edge,d.block):blocks[k].update(e)
    rows=[]
    for e,k,y in zip(d.edge,d.block,d.year):
        if not all((c,j) in prob for c in e for j in (2023,2024,2025)):continue
        row=dict(edge=e,year=y)
        local=np.mean([prop[c,j] for c in e for j in (2023,2024,2025) if j!=y],axis=0)
        a,b=[prob[c,y] for c in e]
        A,B=(a>0).astype(float),(b>0).astype(float)
        s=a*b; u=a+b-s; S=A*B; U=A+B-S
        # Exact decomposition of intersection/(intersection+unique), average both update orders.
        for tag,mask in [('lo',forest&(h<0)),('hi',forest&(h>=0))]:
            if not u[mask].sum():continue
            i,j,I,J=[v[mask].sum() for v in [s,u-s,S,U-S]]
            if i+J<=0:continue
            small=i/(i+j);large=I/(I+J)
            num=.5*(I/(I+j)-small+large-i/(i+J))
            den=large-small-num
            for binname,binmask in [('zero',local==0),('occasional',(local>0)&(local<=.25)),('widespread',local>.25)]:
                subset=mask&binmask
                row[tag+'_'+binname]=S[subset].sum()/(I+J)-s[subset].sum()/(i+j)
            for key,v in dict(two=small,all=large,delta=large-small,shared=num,unique=den).items():row[tag+'_'+key]=v
        if 'lo_all' in row and 'hi_all' in row:
            for key in ['two','all','delta','shared','unique','zero','occasional','widespread']:row[key]=row['lo_'+key]-row['hi_'+key]
        routes=np.log([nr[c,y] for c in e])
        row.update(logroutes=routes.mean(),gap=abs(routes[0]-routes[1]))
        refs=[prob[c,y] for c in sorted(blocks[k]-set(e)) if (c,y) in prob]
        if len(refs)>=4:
            reg=np.mean(refs,axis=0)
            for label,m in [('birds',U>0),('forest',(U>0)&forest)]:
                scales=np.column_stack([2*local-1,2*reg-1,area])
                X=np.column_stack([np.ones(len(h)),h,scales,h[:,None]*scales])
                for mode,w,v in [('two',u,s),('full',U,S)]:
                    x=X[m]*np.sqrt(w[m,None])
                    co,_,rank,sv=np.linalg.lstsq(x,v[m]/np.sqrt(w[m]),rcond=1e-9)
                    if rank!=8:continue
                    row[label+mode+'cond']=sv[0]/sv[-1]
                    for name,z in zip(['local','regional','range'],co[-3:]):row[label+mode+name]=z
        rows.append(row)
    z=d.merge(pd.DataFrame(rows),on=['edge','year'],validate='1:1')
    targets=['two','all','delta','shared','unique','lo_delta','hi_delta','lo_shared','lo_unique','hi_shared','hi_unique','zero','occasional','widespread']
    f=retain(z,targets)
    assert np.allclose(f.zero+f.occasional+f.widespread,f.delta)
    out=dict(partition=estimate(f,targets,CONTEXT))
    part=out['partition']['fit']
    assert abs(part['delta']['value']+.13659317777)<1e-8
    assert abs(part['unique']['value']+part['shared']['value']-part['delta']['value'])<1e-10
    for label in ['birds','forest']:
        cols=[]
        for name in ['local','regional','range']:
            pair=[label+m+name for m in ['two','full']]
            change=label+'change'+name
            z[change]=z[pair[1]]-z[pair[0]]
            cols.extend(pair+[change])
        w=retain(z,cols)
        if label=='forest':
            overlap=retain(w,targets)
            out['common_partition']=estimate(overlap,targets,CONTEXT)
            out['common_slopes']=estimate(overlap,cols,CONTEXT)
        for spec,v,c in [('base',w,CONTEXT),('route',w,CONTEXT+['logroutes','gap']),('joint',w.assign(both=w[CROSS[0]]*w[CROSS[1]]),CONTEXT+['both'])]:
            out[label+'_'+spec]=estimate(v,cols,c)
        stable=retain(w[(w[label+'twocond']<=50)&(w[label+'fullcond']<=50)],cols)
        out[label+'_stable']=estimate(stable,cols,CONTEXT)
        out[label+'_condition']=np.quantile(w[label+'twocond'],[.5,.95,1]).tolist()
        fit=out[label+'_base']['fit']
        ps=sorted([fit[label+'two'+s] for s in ['local','regional','range']],key=lambda v:v['p'])
        prev=0
        for i,r in enumerate(ps):
            prev=max(prev,min(1,r['p']*(3-i)))
            r['holm3']=prev
    print(json.dumps(out,allow_nan=False,indent=2))
if __name__=='__main__':solve()
