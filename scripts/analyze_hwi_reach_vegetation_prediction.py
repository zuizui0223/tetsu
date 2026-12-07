#!/usr/bin/env python3
"""Fixed comparison of connector reach and shared-edge vegetation configuration.
Only authenticated archived outcomes and measured cover; no new raw bird records.
"""
import argparse,collections,gzip,hashlib,itertools,json,math,pathlib,sys,zipfile
import numpy as np
FRAME_SHA='808f304ca21276b6c0f76d8ee4ed802d68a7b2088f7e099c8ff72e0f5f5b5f6f'
REACH_SHA='2cfa675e1a5038d369210ff7d12563e09ddfa0f471394e16c73e9e28cc908f98'
MEAS_SHA='5354bd86bf40e778053a16d1adff883fab7c51ecd5207af618581d4cb0eacb49'
GROUP_BLOB='886c81db3b174ecbdbb83b19625fea49bda10c2c'
YEARS=('2023','2024','2025');CATS=('active_normal','inactive_normal')
MASKS=('woody','low_natural_vegetation')
FRACTIONS=tuple(i/10 for i in range(1,10))
ALPHA=.01;NBOOT=1999;SEED=20261201
def read(p,h,*members):
    data=p.read_bytes()
    if hashlib.sha256(data).hexdigest()!=h:raise ValueError('SHA mismatch '+str(p))
    with zipfile.ZipFile(p) as z:
        if z.testzip() is not None:raise ValueError('CRC mismatch')
        return [json.loads(z.read(m)) for m in members]
def key(r):return tuple(sorted((tuple(r['a']),tuple(r['b']))))
def gkey(r):return tuple(sorted(map(tuple,r['edge'])))
def block(r):return r['continent'],tuple(r['block'])
def ix(rr,k=key):
    d={k(r):r for r in rr}
    if len(d)!=len(rr):raise ValueError('Duplicate key')
    return d
def group_rows(p,f,reach):
    raw=p.read_bytes()
    assert hashlib.sha1(('blob '+str(len(raw))+'\0').encode()+raw).hexdigest()==GROUP_BLOB
    j=json.loads(gzip.decompress(raw))
    assert j['frame_sha256']==FRAME_SHA
    with zipfile.ZipFile(reach) as z:assert j['reach_sha256']==hashlib.sha256(z.read('rail_component_reach.json')).hexdigest()
    d={};errors=[]
    for r in j['rows']:
        k=(str(r['year']),gkey(r))
        if k in d:raise ValueError('Duplicate group row')
        z=f[k[0]][k[1]]
        assert r['block']==[z['continent'],*z['block']]
        assert all(r['cross_'+c]==z['cross_'+c] for c in CATS)
        assert 0<=r['photo_low']<=1 and 0<=r['photo_high']<=1
        errors.extend([abs(r['photo_low']-r['photo_high']+z['difference_jaccard']),abs(r['photo_difference']+z['difference_jaccard'])])
        d[k]=float(r['photo_low'])
    assert set(d)=={(y,k) for y in YEARS for k in f[y]} and len(d)==1611 and max(errors)<1e-12
    return d,{'group_rows':len(d),'max_identity_error':max(errors),'git_blob_sha1':GROUP_BLOB,'sha256':hashlib.sha256(raw).hexdigest()}
def prepare(a):
    f,=read(a.frame,FRAME_SHA,'frozen_hwi_537_frame.json')
    r,=read(a.reach,REACH_SHA,'rail_component_reach.json')
    g,m=read(a.measurement,MEAS_SHA,'hwi_vegetation_geometry.json','hwi_vegetation_measurement.json')
    assert f['n']==537 and f['version']=='frozen-hwi-537-model-frame-v1'
    assert r['exact_crossing_and_grid_km_replay'] and r['n_supported_edges']==1645
    assert m['status']=='measured' and m['measurement_support']=={'boundaries':529,'blocks':72,'active_varying_blocks':28}
    assert m['frame_sha256']==FRAME_SHA and m['reach_sha256']==REACH_SHA
    for name in ('version','frame_sha256','reach_sha256','geometry_support','window_fractions','window_m','pixel_m','masks','connectivity'):
        assert g[name]==m[name]
    assert tuple(m['window_fractions'])==FRACTIONS and m['window_m']==1000 and m['pixel_m']==10 and m['connectivity']=='4-neighbour'
    assert m['masks']=={'woody':[10,95],'low_natural_vegetation':[20,30]}
    F={y:ix(f['years'][y]) for y in YEARS};R=ix(r['edges']);G=ix(g['rows']);M=ix(m['rows'])
    assert len(G)==len(M)==537 and set(G)==set(M) and set(G)<=set(R)
    assert all(set(v)==set(M) for v in F.values())
    L,audit=group_rows(a.groups,F,a.reach)
    fields=tuple(f['model_fields'])
    assert len(fields)==len(set(fields))
    models={'A':fields+tuple('cover_'+k for k in MASKS)}
    reach=tuple('reach_'+k for k in CATS);veg=tuple('span_'+k for k in MASKS)
    models.update(AR=models['A']+reach,AC=models['A']+veg,ARC=models['A']+reach+veg)
    out=[];nodes={};fail=collections.Counter();maxerr=0.;all_windows=0
    for k in sorted(M):
        z=M[k];gz=G[k]
        assert all(z[n]==gz[n] for n in gz)
        for y in YEARS:
            assert block(F[y][k])==block(z)
            for c in CATS:
                assert all(z[c][field]==R[k][c][field] for field in ('crossings','reach_km')) and (F[y][k]['cross_'+c]>0)==(z[c]['crossings']>0)
        for n in k:
            if n in nodes and nodes[n]!=block(z):raise ValueError('Endpoint shared across blocks')
            nodes[n]=block(z)
        assert tuple(w['fraction'] for w in z['windows'])==FRACTIONS
        all_windows+=len(z['windows']);fail.update(w['status'] for w in z['windows'])
        complete=all(w['status']=='complete' for w in z['windows'])
        assert complete==z['measurement_complete']
        for w in z['windows']:
            if w['status']!='complete':continue
            assert w['valid_fraction']==1.
            for mask in MASKS:
                q=w['metrics'][mask]
                assert 0<=q['spanning_area_fraction']<=q['cover_fraction']<=1
                assert bool(q['spanning_area_fraction']>0)==q['spanning_patch_present']
        if not complete:
            assert z['measurement'] is None;continue
        extras={}
        for mask in MASKS:
            for field in ('cover_fraction','spanning_area_fraction','spanning_patch_present'):
                v=math.fsum(w['metrics'][mask][field] for w in z['windows'])/9
                maxerr=max(maxerr,abs(v-z['measurement'][mask][field]))
            extras['cover_'+mask]=z['measurement'][mask]['cover_fraction']
            extras['span_'+mask]=z['measurement'][mask]['spanning_area_fraction']
        for c in CATS:extras['reach_'+c]=math.log1p(z[c]['reach_km'])
        out.append({'key':k,'block':block(z),'continent':z['continent'],'x':[{**{h:float(F[y][k][h]) for h in fields},**extras} for y in YEARS],
          'relative':[-F[y][k]['difference_jaccard'] for y in YEARS],'low':[L[y,k] for y in YEARS]})
    assert all_windows==4833 and fail=={'complete':4818,'incomplete_class_grid':15}
    assert maxerr<1e-12 and len(out)==529 and len({r['block'] for r in out})==72
    assert len(set(nodes.values()))==72
    audit.update(measurement_windows=all_windows,window_status=dict(fail),max_measurement_replay_error=maxerr,tiles=len(m['tile_receipts']),complete_boundaries=len(out))
    return out,models,audit
def predict(X,y,Xt,groups):
    counts=collections.Counter(groups);w=np.array([1/counts[b] for b in groups]);w/=w.sum()
    mu=w@X;sd=np.sqrt(w@((X-mu)**2));use=sd>1e-10
    A=(X[:,use]-mu[use])/sd[use];B=(Xt[:,use]-mu[use])/sd[use];y0=float(w@y)
    beta=np.linalg.solve((A*w[:,None]).T@A+ALPHA*np.eye(A.shape[1]),A.T@(w*(y-y0)))
    return y0+B@beta
def arrays(rows,fields,yy,outcome):
    X=np.array([[math.fsum(r['x'][i][k] for i in yy)/len(yy) for k in fields] for r in rows])
    y=np.array([math.fsum(r[outcome][i] for i in yy)/len(yy) for r in rows])
    assert np.isfinite(X).all() and np.isfinite(y).all()
    return X,y
def evaluate(rows,models,outcome,scheme,train_years,test_years):
    groups=[r['block'] for r in rows];blocks=sorted(set(groups));labels=groups if scheme!='continent' else [r['continent'] for r in rows]
    loss={n:np.full(len(rows),np.nan) for n in models};pred={n:np.full(len(rows),np.nan) for n in models}
    for fold in sorted(set(labels)):
        ir=[i for i,b in enumerate(labels) if b!=fold];it=[i for i,b in enumerate(labels) if b==fold];gb=[groups[i] for i in ir]
        if len(ir)<100 or len(set(gb))<20:return {'status':'insufficient_train_support','fold':str(fold),'rows':len(ir),'blocks':len(set(gb))}
        assert not (set(gb)&{groups[i] for i in it})
        tr=[rows[i] for i in ir];te=[rows[i] for i in it]
        for n,fields in models.items():
            X,y=arrays(tr,fields,train_years,outcome);Xt,yt=arrays(te,fields,test_years,outcome)
            p=predict(X,y,Xt,gb);pred[n][it]=p;loss[n][it]=(yt-p)**2
    assert all(np.isfinite(v).all() for v in loss.values())
    v={n:np.array([np.mean([z[i] for i,b in enumerate(groups) if b==k]) for k in blocks]) for n,z in loss.items()}
    mse={n:float(z.mean()) for n,z in v.items()}
    rng=np.random.default_rng(SEED);draw=rng.integers(0,len(blocks),size=(NBOOT,len(blocks)))
    comparisons={}
    for left,right in [('AR','ARC'),('AC','ARC'),('AR','AC'),('A','AR'),('A','AC'),('A','ARC')]:
        d=v[left]-v[right];mu=float(d.mean());boot=d[draw].mean(axis=1)
        # Four primary spatial tests: 2 nested comparisons x 2 outcomes.
        # Secondary schemes report point improvements only for gate.
        ci=np.quantile(boot,[.05/8,1-.05/8]) if scheme=='spatial' and right=='ARC' and left in ('AR','AC') else None
        comparisons[left+'_to_'+right]={'delta_mse':mu,'relative_improvement_pct':100*mu/mse[left],
          'family95_block_loss_range':None if ci is None else ci.tolist(),'positive_blocks':int((d>1e-12).sum()),'negative_blocks':int((d< -1e-12).sum())}
    return {'status':'estimated','n':len(rows),'blocks':len(blocks),'mse':mse,'comparisons':comparisons,
        'block_losses':[{'continent':b[0],'block':list(b[1]),'mse':{n:float(v[n][i]) for n in models}} for i,b in enumerate(blocks)],
        'predictions':[{'key':[list(c) for c in r['key']],'actual':arrays([r],(),test_years,outcome)[1][0].item(),'predicted':{n:float(z[i]) for n,z in pred.items()}} for i,r in enumerate(rows)]}
def main():
    p=argparse.ArgumentParser()
    for k in ('frame','reach','measurement','groups','out'):p.add_argument('--'+k,type=pathlib.Path,required=True)
    a=p.parse_args();rows,models,audit=prepare(a);out={'version':'hwi-reach-vegetation-fixed-comparison-v1','audit':audit,'models':models,'alpha':ALPHA,'bootstrap':{'seed':SEED,'n':NBOOT,'family':4},'results':{}}
    for response in ('relative','low'):
        rr={}
        for name,tr,te in [('spatial',(0,1,2),(0,1,2)),('forward_2025',(0,1),(2,)),('continent',(0,1,2),(0,1,2))]:
            rr[name]=evaluate(rows,models,response,name,tr,te)
        rr['gates']={}
        for c in ('AR_to_ARC','AC_to_ARC'):
            ok=all(rr[s]['status']=='estimated' for s in ('spatial','forward_2025','continent'))
            rr['gates'][c]=bool(ok and rr['spatial']['comparisons'][c]['family95_block_loss_range'][0]>0 and all(rr[s]['comparisons'][c]['delta_mse']>0 for s in ('spatial','forward_2025','continent')))
        out['results'][response]=rr
    out['limits']=['Same biological source, no new observations. Vegetation configuration measured at nine sampled windows across a grid edge, not along railway or a species-specific corridor. Fixed-fold loss resampling not full prediction uncertainty. No causal inference.']
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    slim={k:v for k,v in out.items() if k!='results'}
    slim['results']={r:{s:{k:v for k,v in x.items() if k not in ('block_losses','predictions')} if s!='gates' else x for s,x in rr.items()} for r,rr in out['results'].items()}
    print(json.dumps(slim,allow_nan=False),flush=True)
if __name__=='__main__':main()
