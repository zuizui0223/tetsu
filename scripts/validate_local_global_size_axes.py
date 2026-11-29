#!/usr/bin/env python3
"""Independent plot-survey checks of the fixed global height/SSD axes.
Rail: matched original Slovenian same-site, same-side BS vs BT, and SZ vs BT.
Road: MIREN paired 100m2 roadside vs interior, not railway plots.
No raw field coordinates, species lists, or observer identifiers exported.
"""
import argparse,csv,hashlib,json,math,re
from collections import Counter,defaultdict
from pathlib import Path
from statistics import mean
import numpy as np
from scipy.stats import t
from openpyxl import load_workbook
from scan_world_railstatus_verified_plant_size import parse_scaled,add_size,load_life,fetch_fig,SIZE_SHA,LIFE_SHA
from audit_railstatus_disturbance_trait_sources import norm
H='height_nonwoody';D='stem_density_nonwoody';S='seed_mass_nonwoody'
SLO_SHA='26be7ca9513dd54136d4ec499d8413c1cb288045f87fe3cf8814731f2edac99f'
MIREN_MD5='b640195cc44f252ccb6ddb28eb6fff13'
def name(s):
    # Require an actual species binomial, no genus-only names, aggregates,
    # hybrids, authorship guessing or taxonomic synonym imputation.
    return norm(s.strip()) if isinstance(s,str) and re.fullmatch(r'[A-Z][a-z-]+ [a-z][a-z-]+',s.strip()) and s.split()[-1] not in ('sp','spp','agg','sect','indet','cf','aff') else None
def records(path,sheet):
    w=load_workbook(path,read_only=True,data_only=True)
    try:
        it=iter(w[sheet].values);header=next(it)
        return [dict(zip(header,r)) for r in it if any(x is not None for x in r)]
    finally:w.close()
def read_slo(path):
    if hashlib.sha256(path.read_bytes()).hexdigest()!=SLO_SHA:raise ValueError('SLO original bytes changed')
    loc,z,s,tr=[records(path,x) for x in ('locations','zones','species','traits')]
    if tuple(map(len,(loc,z,s,tr)))!=(92,482,6331,312):raise ValueError('SLO census changed')
    tax={r['EPPO_code']:r for r in tr}
    names=defaultdict(set)
    for r in s:names[r['EPPO_code']].add(name(r['latin_name']))
    # Exclude ambiguous species labels, retain all original codes in denominator.
    code_names={c:next(iter(v)) for c,v in names.items() if len(v)==1 and None not in v}
    counts=Counter(code_names.values());code_names={c:n for c,n in code_names.items() if counts[n]==1}
    plots=defaultdict(set)
    for r in s:plots[(r['location_id'],r['zone_id'])].add(r['EPPO_code'])
    if sum(map(len,plots.values()))!=6295:raise ValueError('SLO distinct incidence mismatch')
    if any(len(plots[r['location_id'],r['zone_id']])!=r['richness'] for r in z):raise ValueError('SLO richness mismatch')
    by=defaultdict(dict);lm={r['location_id']:r for r in loc}
    for r in z:
        if r['area'] in ('BS','BT','SZ') and r['area_side'] in ('L','R'):
            key=(r['location_id'],r['area_side']);zone=r['area']
            if zone in by[key]:raise ValueError('SLO duplicate zone')
            by[key][zone]=plots[r['location_id'],r['zone_id']]
    return {'by':by,'meta':lm,'names':code_names,'tax':tax,'qa':{'n_locations':len(loc),'n_zones':len(z),'n_species_codes':len(tax),'unambiguous_binomials':len(code_names),'bs_bt_pairs':sum('BS' in v and 'BT' in v for v in by.values()),'sz_bt_pairs_with_explicit_side':sum('SZ' in v and 'BT' in v for v in by.values()),'excluded_sz_no_side':sum(r['area']=='SZ' and r['area_side'] not in ('L','R') for r in z)}}
def read_miren(path):
    if hashlib.md5(path.read_bytes()).hexdigest()!=MIREN_MD5:raise ValueError('MIREN original bytes changed')
    obs=defaultdict(set);ids=defaultdict(set);qa=Counter()
    with path.open(encoding='utf-8-sig',newline='') as f:
        rdr=csv.DictReader(f)
        if not {'Plot_id','Region','Road','Site','Plot','Year','Accepted.Name.MIREN'}<=set(rdr.fieldnames):raise ValueError('MIREN schema changed')
        for r in rdr:
            qa['rows']+=1
            region,road,site,year,zone,pid=[r[k].strip() for k in ('Region','Road','Site','Year','Plot','Plot_id')]
            if not all((region,road,site,year,zone,pid)) or not year.isdigit() or not 2007<=int(year)<=2023 or not re.fullmatch('[123][A-Za-z]?',zone) or not pid.endswith('.'+zone):continue
            k=(region,road,site,int(year),int(zone[0]))
            ids[k].add(pid)
            raw=r['Accepted.Name.MIREN'].strip()
            if raw:obs[k].add(raw)
    if qa['rows']!=167804:raise ValueError('MIREN original rows changed')
    by=defaultdict(dict)
    for k,v in obs.items():
        if len(ids[k])==1:by[k[:-1]][k[-1]]=v
    qa['regions']=len({k[0] for k in by})
    if qa['regions']<20:raise ValueError('MIREN region census incomplete')
    return {'by':by,'qa':dict(qa)}
def trait_table(names):
    names=sorted(set(n for n in names if n is not None))
    lookup={n:[i] for i,n in enumerate(names)};allowed=set(range(len(names)))
    life=load_life(lookup,allowed)
    rows,audit=parse_scaled(fetch_fig(25600650,45643398,SIZE_SHA));audit.update(add_size(life,rows,lookup,allowed))
    return {n:life[i] for n,i in ((n,ids[0]) for n,ids in lookup.items()) if i in life},audit
def panel_value(ids,mapname,traits,perennial,gate,min_n,source_perennial=None):
    # Primary denominator: original source taxa with known eligible life form;
    # also retain overall matching fractions so missing life form is visible.
    eligible=[];complete=[];known_life=0
    for code in ids:
        q=traits.get(mapname(code),{})
        w,a=q.get('woody'),q.get('annual_nonwoody')
        known_life+=int(w is not None and (not perennial or a is not None or w==1))
        if w!=0 or (perennial and a!=0):continue
        if source_perennial is not None and not source_perennial(code):continue
        eligible.append(q)
        if q.get(H) is not None and q.get(D) is not None:complete.append(q)
    if len(complete)<min_n or len(complete)/len(eligible)<gate:return None
    return {'height':mean(q[H] for q in complete),'ssd':mean(q[D] for q in complete),'joint_known':len(complete),'eligible':len(eligible),'original':len(ids),'life_known':known_life}
def delta(a,b):
    return [a[k]-b[k] for k in ('height','ssd')]
def stats(x):
    arr=np.asarray(x,dtype=float);n=len(arr)
    if n==0:return {'n':0,'status':'insufficient'}
    m=arr.mean(axis=0);ci=None if n<2 else np.stack((m-t.ppf(.975,n-1)*arr.std(axis=0,ddof=1)/np.sqrt(n),m+t.ppf(.975,n-1)*arr.std(axis=0,ddof=1)/np.sqrt(n)),axis=1).tolist()
    return {'n':n,'status':'estimated' if n>=5 else 'descriptive_only','axes':['height','ssd'],'mean':m.tolist(),'ci95_t':ci,'negative_height_units':int((arr[:,0]<0).sum()),'positive_ssd_units':int((arr[:,1]>0).sum()),'joint_direction_units':int(((arr[:,0]<0)&(arr[:,1]>0)).sum())}
def slo_panels(src,traits):
    out={}
    for near in ('BS','SZ'):
      for perennial in (True,False):
       for mn,gate in ((5,.5),(3,.25)):
        sites=defaultdict(list);support=[]
        for (site,side),z in sorted(src['by'].items()):
            if near not in z or 'BT' not in z:continue
            a,b=[panel_value(z[x],src['names'].get,traits,perennial,gate,mn) for x in (near,'BT')]
            if a is None or b is None:continue
            sites[site].append(delta(a,b));support.extend((a,b))
        routes=defaultdict(list)
        for site,ds in sites.items():routes[src['meta'][site]['track_section_number']].append(np.mean(ds,axis=0))
        ds=[np.mean(v,axis=0) for v in routes.values()]
        out[f'{near}_BT_perennial{perennial}_min{mn}_gate{gate}']={'matched_sites':len(sites),'matched_sides':sum(map(len,sites.values())),'routes':stats(ds),'median_total_taxon_coverage':float(np.median([s['joint_known']/s['original'] for s in support])) if support else None}
    return out
def miren_panels(src,traits):
    out={}
    for perennial in (True,False):
      for mn,gate in ((5,.5),(3,.25)):
       first={}
       for (reg,road,site,year),z in sorted(src['by'].items()):
        if (reg,road,site) in first or not {1,3}<=set(z):continue
        a,b=[panel_value(z[x],name,traits,perennial,gate,mn) for x in (1,3)]
        if a is None or b is None:continue
        first[reg,road,site]=(delta(a,b),a,b)
       roads=defaultdict(list)
       for (reg,road,site),v in first.items():roads[reg,road].append(v)
       regs=defaultdict(list)
       for (reg,road),v in roads.items():
        if len(v)>=4:regs[reg].append((np.mean([x[0] for x in v],axis=0),len(v)))
       regs={k:v for k,v in regs.items() if len(v)>=2}
       means={k:np.mean([x[0] for x in v],axis=0).tolist() for k,v in regs.items()}
       out[f'perennial{perennial}_min{mn}_gate{gate}']={'matched_sites_before_road_gate':len(first),'matched_sites':sum(n for v in regs.values() for _,n in v),'roads':sum(map(len,regs.values())),'regions':stats(list(means.values())),'region_effects':means}
    return out
def selftest():
    assert name('Poa pratensis')==norm('Poa pratensis') and name('Poa sp.') is None and name('Poa pratensis L.') is None
    life={'a':{'woody':0,'annual_nonwoody':0,H:-1,D:1},'b':{'woody':0,'annual_nonwoody':0,H:1,D:-1},'c':{'woody':0,'annual_nonwoody':1,H:5,D:5},'d':{'woody':0,'annual_nonwoody':0,H:1}}
    q=panel_value(set(life),lambda x:x,life,True,.5,2)
    assert q['joint_known']==2 and q['eligible']==3 and q['height']==0 and q['ssd']==0
    assert panel_value(set(life),lambda x:x,life,True,.8,2) is None
    print('synthetic checks passed')
def main():
    p=argparse.ArgumentParser();p.add_argument('--slo',type=Path);p.add_argument('--miren',type=Path);p.add_argument('--out',type=Path);p.add_argument('--selftest',action='store_true');a=p.parse_args();selftest()
    if a.selftest:return
    slo=read_slo(a.slo);miren=read_miren(a.miren)
    names=set(slo['names'].values())|{name(n) for z in miren['by'].values() for v in z.values() for n in v}
    tr,audit=trait_table(names)
    out={'version':'local-same-global-axes-v1','source':{'rail':SLO_SHA,'road':MIREN_MD5,'LifeForm':LIFE_SHA,'size_archive':SIZE_SHA},'trait_audit':audit,'rail_qa':slo['qa'],'road_qa':miren['qa'],'rail':slo_panels(slo,tr),'road':miren_panels(miren,tr),'limits':['Original source log-scaled traits, not measured local stature or mechanics','Single-track unsided sleeper plots excluded rather than paired to arbitrary sides. Slovenia within-rail microhabitats; MIREN mountain roadside vs interior, not same target habitat or geography; do not compare effect magnitudes causally','Equal route or region weights; all panels exploratory; primary strict perennial minimum 5 and 50% known-eligible coverage','No exact taxonomy match is imputed; known-life denominator and complete-case restriction limit generalization']}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False));print(json.dumps(out,allow_nan=False))
if __name__=='__main__':main()
