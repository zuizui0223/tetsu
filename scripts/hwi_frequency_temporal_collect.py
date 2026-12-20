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



from hwi_lineage import d,fit,ctl
import pandas as pd
Y=['2018_2022','2023','2024','2025']
def contrast(x,l):
    if not l.any() or l.all():return np.nan
    return float(x[l].mean()-x[~l].mean())
def compute():
    rows=[]
    checks=0
    for r in frame:
        yr=str(r['year']);a,b=map(tuple,r['edge'])
        ref=sorted(region[tuple(r['block'])]-{a,b})
        ref=[c for c in ref if all(c in data[t] and all(data[t][c]) for t in Y)]
        pairs=list(zip(data[yr][a],data[yr][b][::-1]))
        for g in ("low","high"):
            pred=lambda j:(traits[j][0]<21)==(g=="low")
            z=np.mean([sum(map(pred,l&t))/sum(map(pred,l|t)) for l,t in pairs])
            assert abs(z-r['photo_'+g])<1e-10
            checks+=1
        row={'edge':r['edge'],'year':r['year'],'refs':len(ref)}
        if len(ref)<4:
            rows.append(row);continue
        for tag,pool_cells,measure_cells in [('main',ref,ref),('split',ref[::2],ref[1::2])]:
            if len(measure_cells)<4:continue
            pool=sorted(set().union(*(set.union(*data[Y[0]][c]) for c in pool_cells)))
            low=np.array([traits[j][0]<21 for j in pool])
            if min(low.sum(),len(low)-low.sum())<5:continue
            row[tag+'pool']=len(pool)
            hab=np.array([traits[j][1] for j in pool])
            hwi=np.array([traits[j][0] for j in pool])
            f={}
            for t in Y:
                counts=Counter(j for c in measure_cells for j in set.union(*data[t][c]))
                f[t]=np.array([counts[j]/len(measure_cells) for j in pool])
                row[tag+'F'+t]=contrast(f[t],low)
                # Standardize across habitats and reference species; no focal detection conditioning.
                z=pd.get_dummies(hab,dtype=float).to_numpy()
                x=low.astype(float)
                h=np.column_stack([x,f[t]])
                h-=z@np.linalg.lstsq(z,h,rcond=1e-9)[0]
                if h[:,0]@h[:,0]>1e-8:row[tag+'H'+t]=float(h[:,0]@h[:,1]/(h[:,0]@h[:,0]))
            for t in Y:
                pp=list(zip(data[t][a],data[t][b][::-1])) if a in data[t] and b in data[t] else []
                pidx={j:k for k,j in enumerate(pool)}
                acc=defaultdict(list)
                for l,r2 in pp:
                    u=np.array([j in l or j in r2 for j in pool]);y=np.array([j in l and j in r2 for j in pool],float)
                    marg=np.array([(int(j in l)+int(j in r2))/2 for j in pool])
                    for k,v in [('marg',contrast(marg,low)),('both',contrast(y,low)),('union',contrast(u,low)),('jacc',contrast(y[u],low[u]))]:acc[k].append(v)
                    for ft in Y:
                        # Same fixed reference pool. Separate conditional and unconditional estimands.
                        for lab,m in [('j',u),('b',np.ones(len(pool),bool))]:
                            x=low[m].astype(float)
                            z=f[ft][m]
                            V=np.column_stack([np.ones(len(x)),z,z*z])
                            X=np.column_stack([x,y[m]])
                            X-=V@np.linalg.lstsq(V,X,rcond=1e-9)[0]
                            acc[lab+ft].append(float(X[:,0]@X[:,1]/(X[:,0]@X[:,0])) if X[:,0]@X[:,0]>1e-8 else np.nan)
                for k,v in acc.items():
                    if len(v)==2 and np.isfinite(v).all():row[tag+t+k]=float(np.mean(v))
        rows.append(row)
    assert checks==3222
    Path('results/temporal_frequency.json').write_text(json.dumps(rows,allow_nan=False))
if __name__=='__main__':
    replay.build_traits=build
    replay.rebuild_period=collect
    replay.main()
    compute()
