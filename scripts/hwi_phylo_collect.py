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


from hwi_lineage import weights,complete,d,fit,ctl
import dendropy,zipfile
def norm(s):return s.replace('_',' ').strip().casefold()

def groups(tree,idx,cut):
    depth={}
    nodes=list(tree.preorder_node_iter())
    for v in nodes:
        depth[v]=0. if v.parent_node is None else depth[v.parent_node]+v.edge_length
    tips=[depth[v] for v in tree.leaf_node_iter()]
    height=np.median(tips)
    spread=np.ptp(tips)/height
    assert spread<.001
    clades=[]
    desc={}
    for v in reversed(nodes):
        if v.is_leaf():
            nm=norm(v.taxon.label)
            desc[v]=[idx[nm]] if nm in idx else []
        else:
            desc[v]=sum([desc[a] for a in v.child_node_iter()],[])
            if cut==0:
                if len(desc[v])==2 and sum(bool(desc[a]) for a in v.child_node_iter())==2:
                    clades.append(desc[v])
            elif v.parent_node is not None and depth[v.parent_node]<height*(1-cut)<=depth[v] and len(desc[v])>1:
                clades.append(desc[v])
    assert len(set(sum(clades,[])))==sum(map(len,clades))
    return clades,float(height),float(spread)

def moran(x,clades):
    # Unstandardized symmetric adjacency at a given crown-age cutoff.
    z=x-x.mean(axis=0)
    i,j=np.array([(i,j) for c in clades for i in c for j in c if i!=j]).T
    return (z[i]*z[j]).mean(axis=0)/(z*z).mean(axis=0)

def simulate(tree,idx,h,u,y,seed):
    rng=np.random.default_rng(seed)
    l=(h<21).astype(float)
    total=np.asarray(u.sum(axis=1))
    shared=np.asarray(y.sum(axis=1))
    def score(m):
        a=u@m;b=y@m
        with np.errstate(invalid='ignore'):
            return (b/a-(shared-b)/(total-a)).reshape(len(frame),2,-1).mean(1)
    res={}
    obs=score(l[:,None])[:,0]
    for key,cut in [('sister',0),('recent',.05),('broader',.1)]:
        allgroups,H,S=groups(tree,idx,cut)
        mixed=[g for g in allgroups if 0<l[g].sum()<len(g)]
        # Only mixed groups can change the statistic.
        draws=[];changed=[];checks={}
        for batch in range(10):
            m=np.tile(h[:,None],(1,100 if batch else 99))
            for g in mixed:m[g]=rng.permuted(m[g],axis=0)
            b=(m<21).astype(float)
            assert np.all(b.sum(0)==l.sum())
            # Matching sums and sums of squares guarantee the same Moran numerator.
            for g in mixed:
                assert np.allclose(m[g].sum(0),h[g].sum()) and np.all(b[g].sum(0)==l[g].sum())
            if batch==0:
                for frac in [.025,.05,.10]:
                    bins=groups(tree,idx,frac)[0]
                    for label,test in [('binary',np.column_stack([l,b[:,:8]])),('HWI',np.column_stack([h,m[:,:8]]))]:
                        a=moran(test,bins)
                        err=float(np.max(abs(a-a[0])))
                        if frac>=cut:assert err<1e-8
                        checks[label+str(frac)]=[float(a[0]),err]
            draws.append(score(b))
            changed.extend((b!=l[:,None]).sum(0).tolist())
        sims=np.hstack(draws)
        mask=complete(obs+sims.sum(1))
        w=weights(mask.tobytes())
        vals=w@np.nan_to_num(sims)
        value=float(w@np.nan_to_num(obs))
        res[key]=dict(groups=len(allgroups),mixed=len(mixed),eligible=sum(map(len,mixed)),height=H,spread=S,
            changed=float(np.mean(changed)),moran=checks,edges=int(mask.sum()//3),observed=value,
            null_mean=float(vals.mean()),interval=np.quantile(vals,[.025,.975]).tolist(),
            upper=float((1+(vals>=value).sum())/1000),lower=float((1+(vals<=value).sum())/1000))
    return res

def trees():
    for label in ['Hackett','Ericson']:
        with zipfile.ZipFile(label+'.zip') as z,z.open(z.namelist()[0]) as src:
            for i,line in enumerate(src):
                if i>=1000:break
                if i%100:continue
                t=dendropy.Tree.get(data=line.decode().strip(),schema='newick',rooting='force-rooted')
                assert len(t.leaf_nodes())==9993
                yield label+str(i+1),t

def compute():
    pairs=[]
    for r in frame:
        a,b=map(tuple,r['edge'])
        yr=data[str(r['year'])]
        pairs.extend(zip(yr[a],yr[b][::-1]))
    ids=sorted(set().union(*(a|b for a,b in pairs)))
    assert len(ids)==4820
    index={v:i for i,v in enumerate(ids)}
    h=np.array([traits[j][0] for j in ids])
    U=np.zeros((len(pairs),len(ids)),dtype=np.int8)
    Y=np.zeros_like(U)
    for i,(a,b) in enumerate(pairs):
        U[i,[index[j] for j in a|b]]=1
        Y[i,[index[j] for j in a&b]]=1
    low=(h<21).astype(float)
    out=dict(edges=np.array([r['edge'] for r in frame]),years=np.array([r['year'] for r in frame]))
    from scipy.sparse import csr_matrix
    u,y=csr_matrix(U,dtype=float),csr_matrix(Y,dtype=float)
    assert np.array_equal(out['edges'],np.array(d.edge.tolist())) and np.array_equal(out['years'].astype(int),d.year)
    names=[norm(traits[j][2]) for j in ids]
    assert len(set(names))==len(names)
    result={'species':len(ids),'trees':{}}
    def delta(u,y,l):
        a=u@l;b=y@l
        return (b/a-(y@(1-l))/(u@(1-l))).reshape(-1,2).mean(1)
    assert np.allclose(delta(u,y,low),d.photo_difference)
    for i,(name,t) in enumerate(trees()):
        tips={norm(v.taxon.label) for v in t.leaf_node_iter()}
        if i==0:
            keep=[j for j,n in enumerate(names) if n in tips]
            idx={names[j]:k for k,j in enumerate(keep)}
            result['matched']=len(keep)
            um,ym=u[:,keep],y[:,keep]
            actual=delta(um,ym,low[keep])
            result['baseline']=fit(d.assign(original=d.photo_difference,matched=actual,change=actual-d.photo_difference),['original','matched','change'],ctl)
        assert set(idx)<=tips
        result['trees'][name]=simulate(t,idx,h[keep],um,ym,20261220+i)
        Path('results/phylo.json').write_text(json.dumps(result,allow_nan=False))
        print(name,len(keep),flush=True)
    assert len(result['trees'])==20

if __name__=='__main__':
    replay.build_traits=build
    replay.rebuild_period=collect
    replay.main()
    compute()
