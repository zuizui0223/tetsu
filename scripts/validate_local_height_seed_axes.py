#!/usr/bin/env python3
"""Fixed-size-axis follow-up to verified local-global SSD analysis.
Rail BS minus BT, road plot1 minus plot3, plus original plot2 gradient.
Source-scaled species traits, not field-measured phenotypes.
Never compare unlike controls as a causal rail-versus-road experiment.
"""
import argparse,json
from collections import defaultdict
from pathlib import Path
from statistics import mean,median
import numpy as np
from scipy.stats import t
from validate_local_global_size_axes import read_slo,read_miren,trait_table,name,H,S,D,SLO_SHA,MIREN_MD5,SIZE_SHA,LIFE_SHA
AXES={'size_pair':(H,S),'size_ssd':(H,S,D)}
GATES=((5,.5),(3,.25))

def profile(ids,resolve,traits,axes,perennial,mn,gate):
    # Strict life-form and same-species complete cases for all selected axes.
    eligible=[];complete=[]
    for ident in sorted(ids):
        q=traits.get(resolve(ident),{})
        if q.get('woody')!=0 or (perennial and q.get('annual_nonwoody')!=0):continue
        eligible.append(q)
        if all(q.get(a) is not None for a in axes):complete.append(q)
    if len(complete)<mn or len(complete)/len(eligible)<gate:return None
    return {'value':np.array([mean(q[a] for q in complete) for a in axes]),'n':len(complete),'eligible':len(eligible),'total':len(ids)}

def stats(v,axes):
    arr=np.asarray(v,dtype=float);n=len(arr)
    if not n:return {'n':0,'status':'insufficient'}
    m=arr.mean(axis=0)
    ci=None if n<2 else np.stack((m-t.ppf(.975,n-1)*arr.std(axis=0,ddof=1)/np.sqrt(n),m+t.ppf(.975,n-1)*arr.std(axis=0,ddof=1)/np.sqrt(n)),axis=1).tolist()
    return {'n':n,'status':'estimated' if n>=5 else 'descriptive_only','axes':axes,'mean':m.tolist(),'ci95_t':ci,'negative_units':(arr<0).sum(axis=0).tolist(),'positive_units':(arr>0).sum(axis=0).tolist(),'both_size_negative':int(((arr[:,0]<0)&(arr[:,1]<0)).sum()),'both_size_positive':int(((arr[:,0]>0)&(arr[:,1]>0)).sum()),'leave_one_out_range':np.stack((np.min([(n*m-a)/(n-1) for a in arr],axis=0),np.max([(n*m-a)/(n-1) for a in arr],axis=0)),axis=1).tolist() if n>1 else None}

def rail(src,tr,axes,per,mn,gate):
    sites=defaultdict(list);cov=[]
    for (site,side),z in sorted(src['by'].items()):
        if not {'BS','BT'}<=set(z):continue
        a,b=[profile(z[k],src['names'].get,tr,axes,per,mn,gate) for k in ('BS','BT')]
        if a is None or b is None:continue
        sites[site].append(a['value']-b['value']);cov.extend((a['n']/a['total'],b['n']/b['total']))
    routes=defaultdict(list)
    for site,vals in sites.items():routes[src['meta'][site]['track_section_number']].append(np.mean(vals,axis=0))
    effects=[np.mean(v,axis=0) for v in routes.values()]
    return {'sites':len(sites),'sides':sum(map(len,sites.values())),'route_effects':np.asarray(effects).tolist(),'result':stats(effects,axes),'median_total_coverage':median(cov) if cov else None}

def road(src,tr,axes,per,mn,gate,zones=(1,3)):
    # First qualifying year per fixed original site; paired areas same source protocol.
    first={}
    for (reg,route,site,year),z in sorted(src['by'].items()):
        if (reg,route,site) in first or not set(zones)<=set(z):continue
        p=[profile(z[k],name,tr,axes,per,mn,gate) for k in zones]
        if any(q is None for q in p):continue
        first[reg,route,site]=[q['value'] for q in p]
    routes=defaultdict(list)
    for (reg,route,site),v in first.items():routes[reg,route].append(v)
    regs=defaultdict(list)
    for (reg,route),v in routes.items():
        if len(v)>=4:regs[reg].append((np.mean(v,axis=0),len(v)))
    regs={k:v for k,v in regs.items() if len(v)>=2}
    profiles={k:np.mean([x[0] for x in v],axis=0) for k,v in regs.items()}
    pairs=[(zones[0],zones[-1])] if len(zones)==2 else [(1,3),(1,2),(2,3)]
    results={}
    for a,b in pairs:
        d={k:(v[zones.index(a)]-v[zones.index(b)]).tolist() for k,v in profiles.items()}
        results[f'{a}_minus_{b}']={'result':stats(list(d.values()),axes),'region_effects':d}
    return {'sites_before_road_gate':len(first),'sites':sum(n for v in regs.values() for _,n in v),'roads':sum(map(len,regs.values())),'region_profiles':{k:v.tolist() for k,v in profiles.items()},'contrasts':results}

def selftest():
    life={'a':{'woody':0,'annual_nonwoody':0,H:1,S:2,D:3},'b':{'woody':0,'annual_nonwoody':0,H:3,S:4},'c':{'woody':0,'annual_nonwoody':1,H:10,S:10,D:10}}
    q=profile(set(life),lambda x:x,life,AXES['size_pair'],True,2,.5)
    assert q['n']==2 and q['value'].tolist()==[2.,3.]
    assert profile(set(life),lambda x:x,life,AXES['size_ssd'],True,2,.5) is None
    q=stats([[1,2],[-1,-2]],AXES['size_pair']);assert q['mean']==[0.,0.] and q['both_size_positive']==1
    print('size axes synthetic checks passed',flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument('--slo',type=Path);p.add_argument('--miren',type=Path);p.add_argument('--out',type=Path);p.add_argument('--selftest',action='store_true');a=p.parse_args();selftest()
    if a.selftest:return
    slo=read_slo(a.slo);miren=read_miren(a.miren)
    names=set(slo['names'].values())|{name(n) for z in miren['by'].values() for v in z.values() for n in v}
    tr,audit=trait_table(names)
    out={}
    for lab,axes in AXES.items():
        for per in (True,False):
            for mn,gate in GATES:
                k=f'{lab}_perennial{per}_min{mn}_gate{gate}'
                out[k]={'rail':rail(slo,tr,axes,per,mn,gate),'road':road(miren,tr,axes,per,mn,gate),'road_three_zones':road(miren,tr,axes,per,mn,gate,(1,2,3))}
    result={'version':'local-paired-height-seed-v1','source':{'rail':SLO_SHA,'road':MIREN_MD5,'LifeForm':LIFE_SHA,'size_archive':SIZE_SHA},'audit':audit,'rail_qa':slo['qa'],'road_qa':miren['qa'],'primary':'size_pair perennial >=5 complete-case taxa, >=50% known eligible life form; equal independent source route/region averages; both predeclared size directions','panels':out,'limits':['Exploratory extension of same field data as previous height-SSD analysis, not new independent studies','Roadside vs interior and ballast shoulder vs toe differ in geography and reference','Seed mass not dispersal distance; species traits not measured local individual phenotypes','Approximate t intervals across routes/regions, no multiplicity correction']}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(result,indent=2,allow_nan=False))
    print(json.dumps(result,allow_nan=False),flush=True)
if __name__=='__main__':main()
