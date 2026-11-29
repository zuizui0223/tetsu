#!/usr/bin/env python3
"""Same-study CzechVeg railway vs road vegetation: frozen global trait axes.
Labels are source habitat/locality text, not independently confirmed rights of way.
No plot-level original taxa or coordinates are exported.
"""
import argparse,hashlib,json
from collections import defaultdict
from pathlib import Path
from statistics import mean,median
import numpy as np
from analyze_CzechVeg_Pladias_rail_road_diaspore_v119 import plot_labels,plot_taxa
from analyze_CzechVeg_rail_road_region_year_area_overlap_v121 import header_source_context
from analyze_CzechVeg_rail_road_same_study_trait_v123 import source_study_meta,common_original_study_blocks
from validate_local_global_size_axes import name,trait_table,panel_value,stats

HEADER_MD5='0bc920462d1f9eac473e7b2a231e6782'
SPECIES_MD5='b296e5e19f03fb3bad0a8347c317f8a3'
SPECS=(('main_same_study_region_decade_area',10,'class4',2,True),
       ('exact_area_sensitivity',10,'exact',2,True),
       ('one_each_sensitivity',10,'class4',1,True))
def verify(path,expected):
    with path.open('rb') as f:d=hashlib.file_digest(f,'md5').hexdigest()
    if d!=expected:raise ValueError('Original CzechVeg file checksum changed')
def compare(blocks,profiles,minimum):
    studies=defaultdict(list);counts={'rail':0,'road':0};cov={'rail':[],'road':[]}
    nblocks=0
    for k,v in sorted(blocks.items(),key=lambda x:str(x[0])):
        groups={g:[profiles[i] for i in v[g] if i in profiles] for g in ('rail','road')}
        if min(map(len,groups.values()))<minimum:continue
        nblocks+=1
        for g in groups:
            counts[g]+=len(groups[g])
            cov[g].extend(p['joint_known']/p['original'] for p in groups[g])
        means={g:np.array([mean(p[f] for p in groups[g]) for f in ('height','ssd')]) for g in groups}
        studies[k[0]].append((means['rail']-means['road'],min(map(len,groups.values()))))
    # Balance overlap within each publication; equal publication weights.
    ds=[np.average([x for x,w in v],axis=0,weights=[w for x,w in v]) for v in studies.values()]
    s=stats(ds)
    loo=[np.mean([x for i,x in enumerate(ds) if i!=j],axis=0) for j in range(len(ds))] if len(ds)>1 else []
    return {'matched_blocks':nblocks,'plots':counts,'study_effect':s,'study_deltas':np.asarray(ds).tolist(),'median_coverage_all_recorded_taxa':{g:median(cov[g]) if cov[g] else None for g in cov},'leave_study_out_range':np.stack((np.min(loo,axis=0),np.max(loo,axis=0)),axis=1).tolist() if loo else None}

def selftest():
    p={'a':{'height':-1.,'ssd':1.,'joint_known':2,'original':4},'b':{'height':0.,'ssd':0.,'joint_known':2,'original':4},'c':{'height':1.,'ssd':0.,'joint_known':2,'original':4}}
    b={('study1','region',2020,'band'):{'rail':['a'],'road':['b']},('study2','region',2020,'band'):{'rail':['c'],'road':['b']}}
    q=compare(b,p,1)
    assert q['study_effect']['n']==2 and q['study_effect']['mean']==[0.,.5]
    assert compare(b,p,2)['study_effect']['status']=='insufficient'
    print('synthetic matching checks passed',flush=True)

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--headers',type=Path);p.add_argument('--species',type=Path);p.add_argument('--out',type=Path);p.add_argument('--selftest',action='store_true')
    a=p.parse_args();selftest()
    if a.selftest:return
    verify(a.headers,HEADER_MD5);verify(a.species,SPECIES_MD5)
    plots,qa=plot_labels(a.headers)
    ctx,qctx=header_source_context(a.headers,plots)
    meta,qstudy=source_study_meta(a.headers,ctx)
    taxa,qtaxa=plot_taxa(a.species,meta,{}, {})
    if qtaxa['n_original_source_species_csv_records_scanned']!=2510340:raise ValueError('Original full species table not reproduced')
    taxa={i:{r[0] for r in v} for i,v in taxa.items()}
    names={name(t) for ts in taxa.values() for t in ts}
    traits,ta=trait_table(names)
    out={}
    for label in ('strict','broad'):
      out[label]={}
      for spec in SPECS:
        blocks,support=common_original_study_blocks(meta,taxa,label,spec)
        res={}
        for per in (True,False):
          for minimum,gate in ((5,.5),(3,.25)):
            profiles={}
            for k,v in taxa.items():
                q=panel_value(v,name,traits,per,gate,minimum)
                if q is not None:profiles[k]=q
            res[f'perennial{per}_min{minimum}_gate{gate}']=compare(blocks,profiles,spec[3])
        out[label][spec[0]]={'metadata_support_before_trait_gating':support,'results':res}
    result={'version':'czechveg-same-study-frozen-axes-v1','header_md5':HEADER_MD5,'species_md5':SPECIES_MD5,'trait_audit':ta,'plot_qa':qa,'context_qa':qctx,'study_qa':qstudy,'species_qa':qtaxa,'panels':out,'primary':'strict habitat text, same title/region/decade/area class, >=2 qualified plots per arm, perennial complete case >=5 taxa and >=50% known eligible life-form taxa; publication-equal average','limits':['Nonrandom field survey, source habitat text only, same publication not guaranteed same field design','All checks exploratory; source-scaled species trait values not measured local individuals','Intervals descriptive t across source studies; <5 studies descriptive only','No unobserved species or unknown life history imputed']}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(result,indent=2,allow_nan=False))
    print(json.dumps(result,allow_nan=False),flush=True)
if __name__=='__main__':main()
