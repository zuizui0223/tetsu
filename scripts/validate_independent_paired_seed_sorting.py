#!/usr/bin/env python3
"""Compare discordant-species seed sorting in independent MIREN road and Kashmir rail plots.
Use the same pair-FE linear probability estimator as Slovenia with crossed
species and spatial-unit cluster intervals. Road weights: equal region,
road within region, site within road. Kashmir weights: equal site, year
within site; spatial cluster=site, not independent railway. Trait values
are the frozen author-standardized log species traits, not local measurements.
No raw taxa, coordinates or original plot identities exported.
"""
import argparse, json
from pathlib import Path
import re
from collections import Counter, defaultdict
import numpy as np
from openpyxl import load_workbook
from validate_local_global_size_axes import read_miren, trait_table, name, H, S, MIREN_MD5, LIFE_SHA, SIZE_SHA
from validate_local_height_seed_axes import road
from validate_slo_paired_seed_sorting import fit
from analyze_Kashmir_same_sites_reference_year_v254 import parse_xlsx_matrix, DRYAD_SHA256, YEARS, REFERENCES

GATES=((5,.5),(3,.25))

def eligible(ids, resolve, traits):
    # Deduplicate resolved exact names; unmatched or ambiguous names are not
    # silently treated as annuals or assigned a functional value.
    ids={resolve(i) for i in ids}
    ids.discard(None)
    life={i for i in ids if traits.get(i,{}).get('woody')==0 and traits[i].get('annual_nonwoody')==0}
    known={i for i in life if all(traits[i].get(k) is not None for k in (H,S))}
    return known,len(life)

def pairsets(a,b,resolve,tr,mn,gate):
    x,nx=eligible(a,resolve,tr);y,ny=eligible(b,resolve,tr)
    if min(len(x),len(y))<mn or min(len(x)/nx,len(y)/ny)<gate:return None
    return x,y

def observations(a,b,tr,pair,site,route):
    return [dict(pair=pair,site=site,route=route,species=i,y=int(i in a),seed=tr[i][S],height=tr[i][H]) for i in sorted(a^b)]

def summarize(rows, spatial_label, minimum=8):
    n=len({r['route'] for r in rows})
    if n<minimum:
        return {'status':'insufficient_spatial_clusters','n':len(rows),'spatial_clusters':n,'required':minimum}
    a=fit(rows,terms=('seed','height'),loo=True)
    a['spatial_cluster_type']=spatial_label
    # Original fit labels are generic in this application.
    if a['status']=='estimated':
        a['positive_only']=a.pop('shoulder_only')
        a['reference_only']=a.pop('toe_only')
    return a

def miren(src,tr,mn,gate,zones=(1,3)):
    first={}
    for (reg,r,site,y),z in sorted(src['by'].items()):
        if (reg,r,site) in first or not set(zones)<=set(z):continue
        p=pairsets(z[zones[0]],z[zones[1]],name,tr,mn,gate)
        if p is not None:first[reg,r,site]=(y,*p)
    rd=defaultdict(list)
    for (reg,r,site),(y,a,b) in sorted(first.items()):
        rd[reg,r].append((site,y,a,b))
    prior=defaultdict(list)
    for (reg,r),p in rd.items():
        if len(p)>=4:prior[reg].append((r,p))
    prior={reg:v for reg,v in prior.items() if len(v)>=2}
    base={'eligible_sites_before_road_gate':len(first),'eligible_sites_after_road_gate':sum(len(p) for v in prior.values() for r,p in v),'eligible_regions_before_discordance_gate':len(prior)}
    # For comparable local sorting, require both kinds of exclusive incidence
    # within a pair, then reapply the independent road/region support gate.
    by=defaultdict(list);qa=Counter()
    for reg,rs in prior.items():
        for r,p in rs:
            inform=[]
            for site,y,a,b in p:
                qa['shared_before_informative_gate']+=len(a&b)
                if a-b and b-a:inform.append((site,y,a,b))
            if len(inform)>=4:by[reg].append((r,inform))
    by={reg:v for reg,v in by.items() if len(v)>=2}
    rows=[]
    for reg,rs in sorted(by.items()):
        for r,p in rs:
            for site,y,a,b in p:
                rows.extend(observations(a,b,tr,(reg,r,site,y),(reg,r),reg))
                qa['informative_pairs']+=1
                qa['shared_after_gates']+=len(a&b)
    result=summarize(rows,'MIREN region')
    # With >=4 sites in each road and >=2 roads per region, each
    # descriptive region slope is also informative if enough taxa;
    # compute same within-pair regression without cross-region inference.
    region_deltas={}
    for reg in sorted(by):
        rr=[r for r in rows if r['route']==reg]
        X=[];Y=[];W=[]
        group=defaultdict(list)
        for r in rr:group[r['pair']].append(r)
        nr=len(by[reg]);ns={r:len(p) for r,p in by[reg]}
        for p,v in group.items():
            x=np.array([[r['seed'],r['height']] for r in v]);y=np.array([r['y'] for r in v],float)
            X.extend(x-x.mean(axis=0));Y.extend(y-y.mean());W.extend([1/nr/ns[p[1]]/len(v)]*len(v))
        X=np.asarray(X);Y=np.asarray(Y);W=np.asarray(W)
        if np.linalg.matrix_rank(X)<2:region_deltas[reg]=None
        else:region_deltas[reg]=np.linalg.lstsq(X*np.sqrt(W[:,None]),Y*np.sqrt(W),rcond=None)[0].tolist()
    return {**base,'retained_regions':len(by),'retained_roads':sum(map(len,by.values())),'qa':dict(qa),'model':result,'region_specific_seed_height_coefficients_descriptive':region_deltas}

def kashmir_name(raw):
    # Publisher headers include taxonomic authorities; retain binomial only
    # for an unambiguous species-level label. Do not infer genera, hybrids,
    # infraspecific aggregates or synonyms. Compare to the previously used
    # original-source binomial parser and report the number of exclusions.
    if not isinstance(raw,str):return None
    m=re.fullmatch(r'\s*([A-Z][A-Za-z-]+)\s+([a-z][a-z-]+)(?:\s+(.+))?\s*',raw)
    if not m or m.group(2) in ('sp','spp','agg','cf','aff','indet','sect'):return None
    suffix=(m.group(3) or '').strip()
    if suffix and (not re.match(r'^[A-Z(]',suffix) or re.search(r'(?:^|\s)(?:subsp\.?|ssp\.?|var\.?|forma|f\.|agg\.?|cf\.?|aff\.?|x|×)(?:\s|$)',suffix,re.I)):return None
    if suffix and ('×' in suffix or ' x ' in suffix):return None
    return name(m.group(1)+' '+m.group(2))

def kashmir(path):
    p,qa=parse_xlsx_matrix(path)
    w=load_workbook(path,read_only=True,data_only=True)
    try:headers=list(next(w.worksheets[0].values))[6:]
    finally:w.close()
    if len(headers)!=123:raise ValueError('Wrong Kashmir taxon headers')
    from audit_SI_CZ_original_continuous_trait_coverage_v220 import binomial
    qa['verbatim_binomial_headers']=sum(name(x) is not None for x in headers)
    qa['previous_parser_binomial_headers']=sum(binomial(x) is not None for x in headers)
    v=[kashmir_name(x) for x in headers];counts=Counter(x for x in v if x is not None)
    qa['authority_stripped_binomial_headers']=sum(x is not None for x in v)
    qa['ambiguous_duplicate_binomial_columns']=sum(n for n in counts.values() if n>1)
    mapping={i:x for i,x in enumerate(v) if x is not None and counts[x]==1}
    qa['unambiguous_exact_binomial_headers']=len(mapping)
    if not mapping:raise ValueError('No species-level names parsed; original header format counts: '+str(qa))
    return p,mapping,qa

def india(plots,mapping,tr,mn,gate,ref,years=YEARS):
    sites=sorted({k[0] for k in plots})
    # For two-year primary, require identical qualified sites in both years.
    keep={};qa=Counter()
    for site in sites:
        q={}
        for y in years:
            a,b=plots.get((site,y,'Track')),plots.get((site,y,ref))
            if a is None or b is None:continue
            qa['valid_original_pairs']+=1
            x=pairsets(a,b,mapping.get,tr,mn,gate)
            if x is not None:
                qa['trait_gate_pairs']+=1
                if x[0]-x[1] and x[1]-x[0]:q[y]=x
        if set(q)==set(years):keep[site]=q
    rows=[]
    for site,q in keep.items():
        for y,(a,b) in sorted(q.items()):
            qa['informative_pairs']+=1;qa['shared']+=len(a&b)
            rows.extend(observations(a,b,tr,(site,y),site,site))
    return {'sites':len(keep),'years':list(years),'reference':ref,'qa':dict(qa),'model':summarize(rows,'Kashmir original site; one railway')}

def selftest():
    tr={str(i):{'woody':0,'annual_nonwoody':0,H:float(i%3),S:float(i)} for i in range(8)}
    q=pairsets(set(map(str,range(5))),set(map(str,range(3,8))),lambda x:x,tr,5,.5)
    assert len(q[0]&q[1])==2 and len(observations(*q,tr,1,1,1))==6
    assert pairsets({'1'},{'2'},lambda x:x,tr,5,.5) is None
    assert kashmir_name('Poa pratensis L.')==name('Poa pratensis')
    assert kashmir_name('Poa pratensis (L.) Smith')==name('Poa pratensis')
    assert kashmir_name('Poa sp.') is None and kashmir_name('Poa pratensis subsp. alpina') is None
    print('discordant-pair coverage and authority parsing tests passed',flush=True)

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--miren',type=Path);p.add_argument('--kashmir',type=Path);p.add_argument('--out',type=Path);p.add_argument('--selftest',action='store_true');a=p.parse_args();selftest()
    if a.selftest:return
    if (a.miren is None)==(a.kashmir is None) or a.out is None:p.error('one original source plus --out required')
    out={'version':'independent-paired-seed-sorting-v1','source':{'LifeForm':LIFE_SHA,'size_archive':SIZE_SHA},'limits':['Same discordant-species estimator as Slovenia, not a causal comparison of transport types.','Fixed species traits, not local seed arrival or germination.','All new inference exploratory. Two-way cluster covariance approximate; report cluster count and any negative variance.','Different physical references in Slovenia, MIREN and Kashmir. A single Kashmir railway is not an independent global railway sample.']}
    if a.miren:
        src=read_miren(a.miren);tr,audit=trait_table({name(n) for z in src['by'].values() for v in z.values() for n in v})
        out.update(study='MIREN road',source_qa=src['qa'],trait_audit=audit)
        out['source']['MIREN_MD5']=MIREN_MD5
        rep=road(src,tr,(H,S),True,5,.5)
        if rep['sites']!=301 or rep['contrasts']['1_minus_3']['result']['n']!=8 or not np.allclose(rep['contrasts']['1_minus_3']['result']['mean'],[.02727,-.01894],atol=2e-5,rtol=0):
            raise ValueError('Prior MIREN strict paired means not reproduced')
        out['replay']=rep['contrasts']['1_minus_3']['result']
        out['panels']={f'min{mn}_gate{gate}_{u}_vs_{v}':miren(src,tr,mn,gate,(u,v)) for mn,gate in GATES for u,v in ((1,3),(1,2),(2,3))}
    else:
        plots,mapping,qa=kashmir(a.kashmir);tr,audit=trait_table(set(mapping.values()))
        out.update(study='Kashmir rail',source_qa=qa,trait_audit=audit)
        out['source']['Dryad_SHA256']=DRYAD_SHA256
        out['panels']={f'min{mn}_gate{gate}_{ref}_{label}':india(plots,mapping,tr,mn,gate,ref,ys) for mn,gate in GATES for ref in ('Embankment',*REFERENCES) for label,ys in (('common_both_years',YEARS),('2014',(2014,)),('2017',(2017,)))}
    a.out.parent.mkdir(parents=True,exist_ok=True)
    a.out.write_text(json.dumps(out,indent=2,allow_nan=False));print(json.dumps(out,allow_nan=False),flush=True)
if __name__=='__main__':main()
