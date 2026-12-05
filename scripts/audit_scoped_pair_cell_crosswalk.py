#!/usr/bin/env python3
"""Exact coarse-cell crosswalk of fixed scoped paired rail geometry.
No raster reads, no biology, no raw coordinates. Replay before export.
"""
import argparse,collections,hashlib,json,math,pathlib,sys,zipfile
from pyproj import Geod,Transformer
import analyze_scoped_paired_worldcover as sp
SCOPED_SHA='7183bb7b21e8477c4c213042b2d296095ebef3ad355a501136c1c782fe5b9bf0'
EDGE_SHA='f793fe90ab286dcd66fc6fce842fe04869f71773f991e235638d773d791bd29a'
def load(p,sha,member):
    if hashlib.sha256(p.read_bytes()).hexdigest()!=sha:raise ValueError('Archive digest changed')
    with zipfile.ZipFile(p) as z:
        if z.testzip() is not None:raise ValueError('CRC failure')
        ns=[n for n in z.namelist() if n.endswith(member)]
        if len(ns)!=1:raise ValueError('Wrong archive')
        return json.loads(z.read(ns[0]))
def cell(xy,tf,a,width):
    k=a.source_coarse_cell(*xy,tf,width)
    if k is None:raise ValueError('Selected point outside original world grid')
    return list(k)
def main():
    p=argparse.ArgumentParser()
    for k in ('helpers','rail-dir','census','status','previous','scoped','edge','out'):p.add_argument('--'+k,type=pathlib.Path,required=True)
    args=p.parse_args();sys.path.append(str(args.helpers.resolve()))
    import audit_world_railstatus_local_pair_support as a
    import analyze_world_railstatus_local_worldcover as cover
    sp.selftest(a)
    old=sp.load(args.previous);sc=load(args.scoped,SCOPED_SHA,'scoped_paired_worldcover.json');edge=load(args.edge,EDGE_SHA,'scoped_single_transect_edge.json')
    if sc['version']!='point-scoped-paired-worldcover-v1' or sc['status']!='analyzed' or edge['version']!='scoped-single-transect-edge-v1':raise ValueError('Wrong source version')
    sp.equal(cover.evaluate(old['pairs']),old['primary']);sp.equal(sp.family(sc['rows']),sc['scoped_family'])
    status=json.loads(args.status.read_text());paths=a.validate_files(args.rail_dir,json.loads(args.census.read_text()))
    lengths,cq=a.census(paths,status);os,ns=sp.draw_both(paths,lengths[a.INACTIVE],a,cover)
    ol,nl,bg,lq,no,nn=sp.local_both(paths,os,ns,a);op,oq,ot=sp.select(os,ol,a,cover);npairs,nq,nt=sp.select(ns,nl,a,cover)
    oldids={p['draw'] for p in op};newids={p['draw'] for p in npairs}
    if len(op)!=126 or len(npairs)!=256 or ot!=126 or nt!=533 or no!=5618 or nn!=8078:raise ValueError('Original support mismatch')
    sp.equal(oq,sc['geometry']['old_pair_reasons']);sp.equal(nq,sc['geometry']['scoped_pair_reasons'])
    if oldids!={r['draw'] for r in old['pairs']} or newids!={r['draw'] for r in sc['rows']} or newids!={r['draw'] for r in edge['rows']}:raise ValueError('Frozen IDs mismatch')
    o={r['draw']:r for r in old['pairs']};oo={r['draw']:r for r in op};n={r['draw']:r for r in sc['rows']};e={r['draw']:r for r in edge['rows']}
    geod=Geod(ellps='WGS84')
    for r in op:
        sp.equal(list(r['block100']),o[r['draw']]['block100']);sp.equal(round(r['distance_m'],1),o[r['draw']]['separation_m'])
    same=oldids&newids;unchanged={p['draw'] for p in npairs if p['draw'] in same and abs(geod.inv(*p['active'],*oo[p['draw']]['active'])[2])<.001}
    if len(same)!=47 or len(unchanged)!=45:raise ValueError('Common centers changed')
    tf=Transformer.from_crs(4326,6933,always_xy=True)
    rows=[]
    for p in npairs:
        i=p['draw'];k={s:cell(p[s],tf,a,200000) for s in ('active','inactive')}
        for s in k:
            fine=cell(p[s],tf,a,100000)
            if [v//2 for v in fine]!=k[s]:raise ValueError('Grid rollup mismatch')
        b=[v//10 for v in p['block100']]
        if b!=n[i]['block1000'] or b!=e[i]['block1000'] or [v//5 for v in k['inactive']]!=b:raise ValueError('Anchor block mismatch')
        rows.append({'draw':i,'active_cell200':k['active'],'inactive_cell200':k['inactive'],'anchor_block1000':b,'disk_complete':sp.complete(n[i]),'transect_complete':all('rail' in e[i][s] for s in ('active','inactive')),'transect_control_complete':all(z in e[i][s] for s in ('active','inactive') for z in ('rail','control_left','control_right'))})
    out={'version':'scoped-rail-pair-cell-crosswalk-v1','source_replay':True,'scoped_sha256':SCOPED_SHA,'edge_sha256':EDGE_SHA,'grid_origin_m':[-17400000,-7400000],'grid_width_m':200000,'epsg':6933,'rows':rows,'counts':{}}
    for name,gate in [('all',lambda r:True),('disk',lambda r:r['disk_complete']),('transect',lambda r:r['transect_complete']),('joint',lambda r:r['disk_complete'] and r['transect_complete']),('joint_control',lambda r:r['disk_complete'] and r['transect_control_complete'])]:
        rr=[r for r in rows if gate(r)];same=[r for r in rr if r['active_cell200']==r['inactive_cell200']]
        out['counts'][name]={'pairs':len(rr),'same_200km_cell_pairs':len(same),'different_cell_pairs':len(rr)-len(same),'same_unique_cells':len({tuple(r['active_cell200']) for r in same}),'all_unique_cells':len({tuple(r[s+'_cell200']) for r in rr for s in ('active','inactive')})}
    if out['counts']['disk']['pairs']!=254 or out['counts']['transect']['pairs']!=253 or out['counts']['joint']['pairs']!=251 or out['counts']['joint_control']['pairs']!=207:raise ValueError('Original raster support mismatch')
    out['limits']=['Exact two endpoint cell keys, no coordinates or species records. Same original draw frame, no new field observations.','Pairs in same 200km cell have identical broad biological response, not two independent communities.','Cross-cell pairs are boundary-selected, not random contrasts or evidence of railway movement.']
    args.out.parent.mkdir(parents=True,exist_ok=True);args.out.write_text(json.dumps(out,indent=2,allow_nan=False))
    print(json.dumps({k:v for k,v in out.items() if k!='rows'},allow_nan=False),flush=True)
if __name__=='__main__':main()
