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
    def knot(k):return (np.maximum(h-k,0)**3-np.maximum(h-45,0)**3)/(45-k)/100
    basis=np.column_stack([(h-21)/10,knot(10)-knot(26),knot(18)-knot(26)])
    U=np.zeros((len(pairs),len(ids)),dtype=np.int8)
    Y=np.zeros_like(U)
    for i,(a,b) in enumerate(pairs):
        U[i,[index[j] for j in a|b]]=1
        Y[i,[index[j] for j in a&b]]=1
    low=(h<21).astype(float)
    out=dict(edges=np.array([r['edge'] for r in frame]),years=np.array([r['year'] for r in frame]))
    from scipy.sparse import csr_matrix
    u,y=csr_matrix(U,dtype=float),csr_matrix(Y,dtype=float)
    for kind,names in [('family',[traits[j][5] for j in ids]),('genus',[traits[j][2].split()[0] for j in ids])]:
        labels,ix=np.unique(names,return_inverse=True)
        ix=ix.ravel()
        out[kind]=labels
        out[kind+'N']=np.bincount(ix)
        out[kind+'L']=np.bincount(ix,weights=low)
        counts=np.zeros((len(pairs),len(labels),4),dtype=np.int16)
        curves=[]
        for i in range(len(pairs)):
            jj=u.indices[u.indptr[i]:u.indptr[i+1]]
            g=ix[jj]
            def add(v):return np.bincount(g,weights=v,minlength=len(labels))
            z=Y[i,jj]
            counts[i]=np.column_stack([add(low[jj]),add(1-low[jj]),add(z*low[jj]),add(z*(1-low[jj]))])
            V=np.column_stack([basis[jj],z])
            V-=np.column_stack([add(v)[g] for v in V.T])/np.bincount(g)[g,None]
            b,_,rank,sv=np.linalg.lstsq(V[:,:3],V[:,3],rcond=1e-9)
            curves.append([*b,sv[0]/sv[-1]] if rank==3 else [np.nan]*4)
        out[kind+'Counts']=counts
        out[kind+'Curves']=np.array(curves)
        # One common species permutation per draw across every year and region.
        groups=[np.where(ix==i)[0] for i in range(len(labels))]
        groups=[j for j in groups if 0<low[j].sum()<len(j)]
        rng=np.random.default_rng(20261220)
        sims=[]
        for batch in range(10):
            m=np.tile(low[:,None],(1,100))
            for j in groups:m[j]=rng.permuted(m[j],axis=0)
            if not batch:m[:,0]=low
            l=u@m
            both=y@m
            total=np.asarray(u.sum(axis=1))
            shared=np.asarray(y.sum(axis=1))
            with np.errstate(invalid='ignore'):
                sims.append(both/l-(shared-both)/(total-l))
        out[kind+'Shuffle']=np.hstack(sims).reshape(len(frame),2,-1).mean(1)
        assert np.allclose(out[kind+'Shuffle'][:,0],[r['photo_difference'] for r in frame])
    np.savez_compressed('results/lineage.npz',**out)

if __name__=='__main__':
    replay.build_traits=build
    replay.rebuild_period=collect
    replay.main()
    compute()
