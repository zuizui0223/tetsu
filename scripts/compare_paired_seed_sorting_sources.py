#!/usr/bin/env python3
"""Cross-study contrast of paired seed sorting; shared species clustered.
This is heterogeneity between two study designs, not a causal transport
mode effect or meta-analysis of independent railway studies.
"""
import argparse,json,math
from pathlib import Path
from collections import defaultdict
import numpy as np
from scipy.stats import t
from validate_local_global_size_axes import read_slo,read_miren,records,trait_table,name
from validate_slo_paired_seed_sorting import collect,fit,cluster_meat
from validate_independent_paired_seed_sorting import pairsets,observations

def road_rows(src,tr,mn,gate):
    first={}
    for (reg,r,site,y),z in sorted(src['by'].items()):
        if (reg,r,site) in first or not {1,3}<=set(z):continue
        p=pairsets(z[1],z[3],name,tr,mn,gate)
        if p is not None:first[reg,r,site]=(y,*p)
    roads=defaultdict(list)
    for (reg,r,site),(y,a,b) in sorted(first.items()):
        roads[reg,r].append((site,y,a,b))
    by=defaultdict(list)
    for (reg,r),p in roads.items():
        if len(p)<4:continue
        p=[(site,y,a,b) for site,y,a,b in p if a-b and b-a]
        if len(p)>=4:by[reg].append((r,p))
    rows=[]
    for reg,rs in sorted(by.items()):
        if len(rs)<2:continue
        for r,p in rs:
            for site,y,a,b in p:rows.extend(observations(a,b,tr,(reg,r,site,y),(reg,r),reg))
    return rows

def matrices(rows,study):
    groups=defaultdict(list)
    for i,r in enumerate(rows):groups[r['pair']].append(i)
    groups={k:v for k,v in groups.items() if {rows[j]['y'] for j in v}=={0,1}}
    rows=[rows[i] for v in groups.values() for i in v]
    pairs=defaultdict(list);sites=defaultdict(set);routes=defaultdict(set)
    for i,r in enumerate(rows):
        pairs[r['pair']].append(i);sites[r['site']].add(r['pair']);routes[r['route']].add(r['site'])
    X=np.array([[r['seed'],r['height']] for r in rows]);y=np.array([r['y'] for r in rows],float);w=np.empty(len(rows))
    for k,ix in pairs.items():
        r=rows[ix[0]];w[ix]=1/len(routes)/len(routes[r['route']])/len(sites[r['site']])/len(ix)
        X[ix]-=X[ix].mean(axis=0);y[ix]-=y[ix].mean()
    if not np.isclose(w.sum(),1):raise ValueError('Unbalanced study mass')
    # Separate slope per source, shared species cluster after combining.
    X=np.column_stack((X,np.zeros_like(X))) if study=='rail' else np.column_stack((np.zeros_like(X),X))
    return X,y,w,[(study,r['route']) for r in rows],[r['species'] for r in rows],len(pairs)

def contrast(a,b):
    A=matrices(a,'rail');B=matrices(b,'road')
    X=np.vstack((A[0],B[0]));y=np.r_[A[1],B[1]];w=np.r_[A[2],B[2]]
    spatial=A[3]+B[3];species=A[4]+B[4];n=len(y);p=4+A[5]+B[5]
    bread=np.linalg.inv(X.T@(w[:,None]*X));beta=bread@(X.T@(w*y));e=y-X@beta
    scores=X*(w*e)[:,None]
    meats=[cluster_meat(scores,ids,p,n) for ids in (spatial,species,list(zip(spatial,species)))]
    # Use the smaller of the two source-specific spatial dfs.
    df=min(len(set(A[3])),len(set(B[3])))-1
    covs={'spatial':bread@meats[0]@bread,'species':bread@meats[1]@bread,'two_way':bread@(meats[0]+meats[1]-meats[2])@bread}
    C=np.array([[1,0,-1,0],[0,1,0,-1]])
    out={'beta':beta.tolist(),'n_rail':len(A[1]),'n_road':len(B[1]),'pairs_rail':A[5],'pairs_road':B[5],'clusters_rail':len(set(A[3])),'clusters_road':len(set(B[3])),'shared_species':len(set(A[4])&set(B[4])),'df':df,'cov_min_eigenvalue':float(np.linalg.eigvalsh(covs['two_way']).min()),'contrasts':{}}
    for label,c in zip(('seed','height'),C):
        m=float(c@beta);q={'delta':m}
        for k,v in covs.items():
            variance=float(c@v@c)
            if variance<=0:q[k]=None;continue
            se=math.sqrt(variance);q[k]={'se':se,'ci95':[m-t.ppf(.975,df)*se,m+t.ppf(.975,df)*se],'p':float(2*t.sf(abs(m/se),df))}
        out['contrasts'][label]=q
    return out

def point(rows):
    X,y,w,*_=matrices(rows,'rail')
    X=X[:,:2];return np.linalg.lstsq(X*np.sqrt(w[:,None]),y*np.sqrt(w),rcond=None)[0].tolist()

def main():
    p=argparse.ArgumentParser();p.add_argument('--slo',type=Path,required=True);p.add_argument('--miren',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args()
    slo=read_slo(a.slo);mir=read_miren(a.miren)
    names=set(slo['names'].values())|{name(n) for z in mir['by'].values() for v in z.values() for n in v};tr,audit=trait_table(names);z=records(a.slo,'zones')
    results={}
    for mn,gate,expected in [(5,.5,[.18944303728126122,-.16730020981700996,-.024773757470813937,.06503441700708523]),(3,.25,[.20510163652862118,-.14450412602372,-.08186892539372266,.12315821247532531])]:
        rr,qa=collect(slo,tr,z,mn,gate)
        rr=[dict(r,species=slo['names'][r['species']]) for r in rr]
        rd=road_rows(mir,tr,mn,gate)
        out=contrast(rr,rd)
        if not np.allclose(out['beta'],expected,atol=1e-9,rtol=0):raise ValueError('Published source slope replay failed: '+str(out['beta']))
        out['road_leave_region_out']=[point([r for r in rd if r['route']!=v]) for v in sorted({r['route'] for r in rd})]
        results[f'{mn}_{gate}']=out
    res={'version':'paired-seed-cross-study-contrast-v1','trait_audit':audit,'results':results,'limits':['Two distinct observational source designs; source and habitat comparison confounded with mode.','Road spatial clusters are regions; rail spatial clusters are routes in one country.','Shared species clustered across studies; approximate covariance and conservative smaller spatial df.','Same earlier source data, exploratory contrast not a new independent experiment.']}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(res,indent=2,allow_nan=False));print(json.dumps(res,allow_nan=False),flush=True)
if __name__=='__main__':main()
