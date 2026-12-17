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
                traits[ids[0]]=(float(row['Hand-Wing.Index']),row['Habitat'])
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

def add_fit(row,name,x,f,y,w,curved=False):
    z=[np.ones(len(x)),x,f,x*f]
    if curved:z.extend([x*x,f*f])
    X=np.column_stack(z)
    b,_,rank,s=np.linalg.lstsq(X*w[:,None],y*w,rcond=1e-9)
    if rank==len(z):
        row[name]=float(b[3])
        if name=='main':
            row['condition']=float(s[0]/s[-1])
            row['lowfreq']=float(b[1]-.5*b[3])
            row['highfreq']=float(b[1]+.5*b[3])
            row['freq_slope']=float(b[2])

def compute():
    rows=[]
    counts=Counter()
    for r in frame:
        yr=str(r['year'])
        a,b=map(tuple,r['edge'])
        ref=region[tuple(r['block'])]-{a,b}
        left,right=data[yr][a],data[yr][b]
        pairs=list(zip(left,right[::-1]))
        for group in ['low','high']:
            checks=[]
            for l,t in pairs:
                pred=lambda j:(traits[j][0]<21)==(group=='low')
                checks.append(sum(map(pred,l&t))/sum(map(pred,l|t)))
            assert abs(np.mean(checks)-r['photo_'+group])<1e-10
            counts['verified']+=1
        if not ref:continue
        row={'edge':r['edge'],'year':r['year'],'refs':len(ref)}
        # Each opposite-observer comparison has equal total weight.
        ids=[];outcome=[];weights=[]
        for l,t in pairs:
            u=sorted(l|t)
            ids.extend(u)
            outcome.extend(int(j in l and j in t) for j in u)
            weights.extend([1/np.sqrt(len(u))]*len(u))
        y=np.array(outcome);w=np.array(weights)
        x=np.array([(traits[j][0]-21)/10 for j in ids])
        row['union_rows']=len(ids)
        row['species_count']=len(set(ids))
        for name,years in [('main',[yr]),('prior',['2018_2022']),('other_years',[t for t in ('2023','2024','2025') if t!=yr]),('half',[yr])]:
            lists=[]
            for t in years:
                for c in sorted(ref):
                    halves=data[t].get(c)
                    if not halves or not all(halves):continue
                    if name=='half':lists.extend(halves)
                    else:lists.append(halves[0]|halves[1])
            if not lists:continue
            if name=='prior':row['prior_refs']=len(lists)
            cnt=Counter(j for u in lists for j in u)
            f=np.array([2*cnt[j]/len(lists)-1 for j in ids])
            add_fit(row,name,x,f,y,w)
            if name!='main':continue
            assert len(lists)==len(ref)
            row['zero_share']=float(np.mean(f==-1))
            add_fit(row,'curved',x,f,y,w,True)
            add_fit(row,'binary',(x>=0).astype(float),f,y,w)
            mask=f>-1
            add_fit(row,'detected',x[mask],f[mask],y[mask],w[mask])
            for group in ['Forest','Shrubland','Grassland','Woodland','nonforest']:
                mask=np.array([(traits[j][1]==group if group!='nonforest' else traits[j][1] not in ('Forest','','NA')) for j in ids])
                if len(set(j for j,v in zip(ids,mask) if v))>=15:
                    add_fit(row,group,x[mask],f[mask],y[mask],w[mask])
        rows.append(row)
    assert counts['verified']==3222 and len(rows)==1551
    return rows

if __name__=='__main__':
    replay.build_traits=build
    replay.rebuild_period=collect
    replay.main()
    rows=compute()
    Path('results/frequency_slopes.json').write_text(json.dumps(rows,allow_nan=False))
    print('Verified 3222 Jaccards, output rows',len(rows))
