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



# Four-state (two observer halves) incidence randomization within disjoint block-years.
# The six possible unordered state pairs are equally likely; a curveball trade
# exchanges a uniformly random subset of reverse-state species between two cells.
from itertools import combinations
from collections import Counter
PAIRS=list(combinations(range(4),2))
DRAWS=199
def trade(mat,rng,n):
    for _ in range(n):
        a,b=rng.integers(len(mat),size=2)
        if a==b:continue
        u,v=PAIRS[int(rng.integers(6))]
        x,y=mat[a],mat[b]
        p=np.flatnonzero((x==u)&(y==v))
        q=np.flatnonzero((x==v)&(y==u))
        if not len(p) or not len(q):continue
        z=rng.permutation(np.r_[p,q])
        x[z[:len(p)]]=u;y[z[:len(p)]]=v
        x[z[len(p):]]=v;y[z[len(p):]]=u

def margins(m):
    return tuple(np.stack([(m==s).sum(axis=a) for s in range(4)]) for a in [0,1])
def jacc(m,ii,jj):
    a,b=m[ii],m[jj]
    out=[]
    for l,r in [(1,2),(2,1)]:
        x=(a&l)>0;y=(b&r)>0
        den=(x|y).sum(1)
        assert np.all(den>0)
        out.append((x&y).sum(1)/den)
    return np.mean(out,axis=0)

def compute():
    rng=np.random.default_rng(20261220)
    sims=np.zeros((len(frame),2,DRAWS+1))
    checks=0;diag=[]
    groups=defaultdict(list)
    for i,r in enumerate(frame):groups[tuple(r['block']),str(r['year'])].append(i)
    for (block,yr),ids in sorted(groups.items()):
        cells=sorted(region[block])
        assert all(c in data[yr] for c in cells)
        ind={c:i for i,c in enumerate(cells)}
        ii,jj=np.array([[ind[tuple(c)] for c in frame[i]['edge']] for i in ids]).T
        pool=sorted(set.union(*(set.union(*data[yr][c]) for c in cells)))
        for g,label in enumerate(['low','high']):
            sp=[j for j in pool if (traits[j][0]<21)==(g==0)]
            m=np.array([[int(j in data[yr][c][0])+2*int(j in data[yr][c][1]) for j in sp] for c in cells],np.uint8)
            obs=jacc(m,ii,jj)
            assert np.max(np.abs(obs-np.array([frame[i]['photo_'+label] for i in ids])))<1e-10
            checks+=len(ids)
            sims[ids,g,0]=obs
            ref=margins(m)
            changed=[]
            # Independent chains for convergence diagnostic, different random streams.
            for start,stop in [(1,101),(101,DRAWS+1)]:
                z=m.copy()
                trade(z,rng,100*len(cells))
                for k in range(start,stop):
                    trade(z,rng,12*len(cells))
                    sims[ids,g,k]=jacc(z,ii,jj)
                    if (k-start)%20==0:
                        assert all(np.array_equal(x,y) for x,y in zip(ref,margins(z)))
                        changed.append(float((z!=m).mean()))
            diag.append(dict(block=block,year=yr,g=label,cells=len(cells),species=len(sp),change=float(np.mean(changed)),chain_difference=float(abs(sims[ids,g,1:101].mean()-sims[ids,g,101:].mean()))))
    assert checks==3222
    np.savez_compressed('results/directional_null.npz',sims=sims,edges=np.array([r['edge'] for r in frame]),years=np.array([r['year'] for r in frame]))
    Path('results/directional_null_qa.json').write_text(json.dumps(dict(checks=checks,draws=DRAWS,diagnostics=diag)))
    print('All original Jaccards reproduced:',checks,'fixed-margin draws:',DRAWS)
if __name__=='__main__':
    replay.build_traits=build
    replay.rebuild_period=collect
    replay.main()
    compute()
