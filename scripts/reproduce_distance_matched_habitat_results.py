#!/usr/bin/env python3
"""Independent audit of the frozen distance-matched habitat estimator.

Recomputes from exported per-site class fractions using stdlib arithmetic.
Does not import the production estimator or resample/select any observations.
"""
import argparse
import collections
import csv
import hashlib
import json
import math
from pathlib import Path
import statistics
import zipfile
from scipy.stats import t

CLASSES = tuple(sorted(('tree','shrub','grass','crop','built','bare','snow',
                        'water','wetland','mangrove','moss_lichen')))
ROLES = ('anchor','short','long')
SIDES = ('active','inactive')
ZONES = ('near','background')
METRICS = ('primary_adjusted_turnover_difference','near_turnover_difference',
           'background_turnover_difference')
EXPECTED = {
 'tetsu_distance_matched_habitat_geometry.zip':
  '7af3733be387292b3590eb61a749dc979f1889a80100f23478d8a9c3dbdccb82',
 'tetsu_distance_matched_habitat_measurement.zip':
  'db7389b6b8d74645e0d7787f3f02b23d38ea2d0bb71aa9b5ac37a9849fafb576',
}

def mean(v):
    return math.fsum(v)/len(v)

def block(r):
    return (r['continent'],*r['block'])

def write_csv(path, rows):
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader();w.writerows(rows)

def main():
    p=argparse.ArgumentParser()
    p.add_argument('source',type=Path)
    p.add_argument('--out',type=Path,default=Path(__file__).parent)
    a=p.parse_args();a.out.mkdir(exist_ok=True,parents=True)
    digests={}
    for name,expected in EXPECTED.items():
        path=a.source/name
        observed=hashlib.sha256(path.read_bytes()).hexdigest()
        assert observed==expected,(name,observed)
        with zipfile.ZipFile(path) as z:
            assert z.testzip() is None
            members=[n for n in z.namelist() if n.endswith('.json')]
            assert len(members)==1
            assert z.read(members[0]) == (a.source/Path(members[0]).name).read_bytes()
        digests[name]=observed
    g=json.loads((a.source/'distance_matched_habitat_geometry.json').read_text())
    j=json.loads((a.source/'distance_matched_habitat_measurement.json').read_text())
    for field in ('version','seed','cell_sha256','source_scan','geometry',
                  'cell_rows','bands_km','max_distance_ratio','draws_per_cell',
                  'old_geometry_sha256','limits'):
        assert j[field]==g[field],field
    assert j['bands_km']==[[10.,25.],[40.,80.]]
    assert j['max_distance_ratio']==1.2
    assert len(g['cell_rows'])==369
    assert len({tuple(r['key']) for r in g['cell_rows']})==369
    selected={tuple(r['key']):r for r in g['cell_rows'] if r['selected']}
    assert len(selected)==131
    for r in selected.values():
        assert len(set(r['draw_ids']))==3
        for leg,(lo,hi) in zip(('short','long'),j['bands_km']):
            aa,ii=r[leg+'_km']
            assert lo<=aa<=hi and lo<=ii<=hi
            assert max(aa,ii)/min(aa,ii)<=1.2
    rows=j['measurement_rows']
    assert len(rows)==len(selected)
    assert set(map(lambda r:tuple(r['key']),rows))==set(selected)
    assert len(set(map(lambda r:tuple(r['key']),rows)))==len(rows)
    fail=collections.Counter();fail_by_role=collections.Counter()
    fail_rows=[];site_status=collections.Counter()
    fraction_sums=[];valid=[];bg_area=[];npix=[];out=[]
    for r in rows:
        gr=selected[tuple(r['key'])]
        assert r['continent']==gr['continent'] and r['block']==gr['block']
        assert set(r['measurements'])==set(ROLES)
        complete=True
        for role in ROLES:
            assert set(r['measurements'][role])==set(SIDES)
            for side in SIDES:
                s=r['measurements'][role][side]
                site_status[s['status']]+=1
                if s['status']!='complete':
                    complete=False
                    fail[s['status']]+=1
                    fail_by_role['|'.join((role,side,s['status']))]+=1
                    fail_rows.append({'cell_x':r['key'][0],'cell_y':r['key'][1],
                                      'continent':r['continent'],'role':role,
                                      'side':side,**s})
                    continue
                assert 0.5<=s['background_area_fraction']<=1
                bg_area.append(s['background_area_fraction'])
                for zone in ZONES:
                    z=s[zone]
                    f=z['fractions']
                    assert set(f)==set(CLASSES)
                    assert all(math.isfinite(x) and 0<=x<=1 for x in f.values())
                    fs=math.fsum(f.values())
                    assert abs(fs-1)<1e-10
                    fraction_sums.append(fs)
                    assert .95<=z['valid_fraction']<=1
                    valid.append(z['valid_fraction'])
                    assert z['n_pixel_centers']>=30
                    npix.append(z['n_pixel_centers'])
        assert type(r['complete']) is bool and r['complete']==complete
        if not complete:continue
        v={}
        for role in ('short','long'):
            for side in SIDES:
                for zone in ZONES:
                    p0=r['measurements']['anchor'][side][zone]['fractions']
                    p1=r['measurements'][role][side][zone]['fractions']
                    tv=math.fsum(abs(p0[c]-p1[c]) for c in CLASSES)/2
                    assert 0<=tv<=1+1e-15
                    v['|'.join((role,side,zone))]=tv
        # Within status change over distance, then active-minus-inactive.
        # Different operation ordering from production code.
        near=(v['long|active|near']-v['short|active|near'])-(
              v['long|inactive|near']-v['short|inactive|near'])
        bg=(v['long|active|background']-v['short|active|background'])-(
            v['long|inactive|background']-v['short|inactive|background'])
        out.append({'cell_x':r['key'][0],'cell_y':r['key'][1],
                    'continent':r['continent'],'block_x':r['block'][0],
                    'block_y':r['block'][1],METRICS[0]:near-bg,
                    METRICS[1]:near,METRICS[2]:bg,**v})
    by=collections.defaultdict(list)
    for r in out:
        by[(r['continent'],r['block_x'],r['block_y'])].append(r)
    fields=METRICS+tuple(v)
    blocks=[]
    for key,rr in sorted(by.items()):
        blocks.append({'continent':key[0],'block_x':key[1],'block_y':key[2],
                       'n_cells':len(rr),**{k:mean([r[k] for r in rr]) for k in fields}})
    G=len(blocks);critical=float(t.ppf(1-.05/(2*3),G-1))
    assert len(out)>=50 and G>=20
    calculated={'family95_three':{},'descriptive_profile':{},'leave_one_block_out':{}}
    differences=[]
    for field in fields:
        vals=[b[field] for b in blocks];m=mean(vals)
        if field in METRICS:
            se=statistics.stdev(vals)/math.sqrt(G)
            ci=[m-critical*se,m+critical*se]
            calculated['family95_three'][field]={'estimate':m,'interval95':ci,'se':se}
            loo=[mean(vals[:i]+vals[i+1:]) for i in range(G)]
            calculated['leave_one_block_out'][field]=[min(loo),max(loo)]
            remote=j['result']['family95_three'][field]
            differences.extend([abs(m-remote['estimate']),*(abs(x-y) for x,y in zip(ci,remote['interval95']))])
            differences.extend(abs(x-y) for x,y in zip(calculated['leave_one_block_out'][field],j['result']['leave_one_block_out'][field]))
        else:
            calculated['descriptive_profile'][field]=m
            differences.append(abs(m-j['result']['descriptive_profile'][field]))
    assert max(differences)<1e-12,max(differences)
    continents=dict(collections.Counter(r['continent'] for r in out))
    nblocks=dict(collections.Counter(r['continent'] for r in blocks))
    assert j['result']['support']=={'cells':len(out),'blocks':G,
                                   'continent_cells':continents,'gate_50_20':True}
    near_status_change={s:calculated['descriptive_profile'][f'long|{s}|near']-
                         calculated['descriptive_profile'][f'short|{s}|near'] for s in SIDES}
    result={'checks_passed':True,'zip_sha256':digests,
            'candidate_cells':len(g['cell_rows']),'selected_cells':len(selected),
            'measured_site_attempts':len(rows)*6,'site_status_counts':dict(site_status),
            'complete_triplets':len(out),'complete_triplet_sites':len(out)*6,
            'complete_triplet_class_vectors':len(out)*12,'blocks':G,
            'continent_cells':continents,'continent_blocks':nblocks,
            'continent_estimator_weights':{c:n/G for c,n in nblocks.items()},
            'failed_site_counts':dict(fail),'failures_by_role_status':dict(fail_by_role),
            'failed_sites':fail_rows,'valid_site_fraction_vectors':len(fraction_sums),
            'maximum_fraction_sum_error':max(abs(x-1) for x in fraction_sums),
            'minimum_valid_fraction':min(valid),'minimum_background_area_fraction':min(bg_area),
            'minimum_zone_pixel_count':min(npix),'tile_receipts':len(j['tile_receipts']),
            'multiplicity_family_size':3,'t_degrees_freedom':G-1,
            't_critical':critical,'compared_scalars':len(differences),
            'maximum_scalar_discrepancy':max(differences),
            'near_status_changes_over_distance':near_status_change,
            'recomputed':calculated}
    (a.out/'audit_results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    write_csv(a.out/'independent_cell_outcomes.csv',out)
    write_csv(a.out/'independent_block_outcomes.csv',blocks)
    print(json.dumps(result,indent=2,allow_nan=False))

if __name__=='__main__':
    main()
