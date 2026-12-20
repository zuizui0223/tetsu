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
                traits[ids[0]]=(float(row['Hand-Wing.Index']),row['Habitat'],row['Species1'],row['Primary.Lifestyle'],row['Trophic.Niche'],row['Family1'],row.get('Range.Size',''))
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
    tree_names=[]
    membership=defaultdict(lambda:[0,0])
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
        tree_names.append(name)
        fullidx={norm(v.taxon.label):j for j,v in enumerate(t.leaf_node_iter())}
        fullpairs={tuple(sorted(g)) for g in groups(t,fullidx,0)[0]}
        for j,k in groups(t,idx,0)[0]:
            a,b=sorted([keep[j],keep[k]],key=lambda v:(h[v],v))
            if h[a]==h[b]:continue
            v=membership[a,b]
            v[0]|=1<<i
            if tuple(sorted([fullidx[names[a]],fullidx[names[b]]])) in fullpairs:v[1]|=1<<i
    assert len(tree_names)==20 and len(keep)==3838
    F=np.zeros((len(frame),len(ids)),dtype=np.float32)
    refs=[]
    for i,r in enumerate(frame):
        cells=region[tuple(r['block'])]-set(map(tuple,r['edge']))
        yr=data[str(r['year'])]
        cells=[c for c in cells if c in yr]
        refs.append(len(cells))
        for c in cells:
            for j in set.union(*yr[c]):F[i,index[j]]+=1
        if cells:F[i]/=len(cells)
    def area(j):
        try:return float(traits[ids[j]][6])
        except ValueError:return np.nan
    meta=[];rows=[]
    for (a,b),(mask,exact) in sorted(membership.items()):
        both=(U[:,a]*U[:,b]).reshape(-1,2)
        num=both.sum(1)
        diff=((Y[:,a]-Y[:,b]).reshape(-1,2)*both).sum(1)
        ha,hb=[traits[ids[j]][1] for j in [a,b]]
        ra,rb=area(a),area(b)
        ratio=max(ra/rb,rb/ra) if ra>0 and rb>0 else np.nan
        for i in np.flatnonzero(num):
            rows.append([len(meta),i,num[i],diff[i]/num[i],refs[i],F[i,a],F[i,b]])
        meta.append([mask,exact,int(h[a]<21<=h[b]),int(ha==hb and ha not in ('','NA')),ratio,h[b]-h[a]])
    np.savez_compressed('results/sisters.npz',meta=np.array(meta),rows=np.array(rows),trees=tree_names)
    Path('results/sister_audit.json').write_text(json.dumps(result,allow_nan=False))

if __name__=='__main__':
    replay.build_traits=build
    replay.rebuild_period=collect
    replay.main()
    compute()
