"""Sensitivity: five equally spaced samples along EACH environmental axis.
Measure accumulated relief, class transitions, and all-five habitat continuity.
Same crossing locations and fixed background sites as endpoint analysis."""
from hwi_directional_environment import make_sites,sample_dem,sample_veg,GEOD,key
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np,pandas as pd,json,math
def main():
    sites,_=make_sites()
    coords=[]
    for r in sites:
        normal=90 if r['edge'][0][1]==r['edge'][1][1] else 0
        d=r['km']*1000
        az=np.array([normal+180,normal+180,normal,normal,normal,normal+270,normal+270,normal+90,normal+90])
        off=d*np.array([.5,.25,0,.25,.5,.5,.25,.25,.5])
        lon,lat,_=GEOD.fwd(np.repeat(r['lon'],9),np.repeat(r['lat'],9),az,off)
        coords.append(np.column_stack([lon,lat]))
    xy=np.array(coords)
    print('transect points',xy.size//2,flush=True)
    with ThreadPoolExecutor(2) as pool:
        h=pool.submit(sample_dem,xy);v=pool.submit(sample_veg,xy)
        h=h.result();v=v.result()
    good=np.isfinite(h).all(1)&np.isin(v,[10,20,30,40,50,60,70,90,95,100]).all(1)
    d=pd.DataFrame(sites);d.edge=d.edge.map(key);d['valid']=good
    for label,ix in [('normal',[0,1,2,3,4]),('tangent',[5,6,2,7,8])]:
        hh=h[:,ix];vv=v[:,ix]
        d['terrain_'+label]=np.where(good,np.abs(np.diff(hh,axis=1)).sum(1)/d.km,np.nan)
        d['cover_'+label]=np.where(good,(vv[:,1:]!=vv[:,:-1]).mean(1),np.nan)
        d['wood_'+label]=np.where(good,np.isin(vv,[10,95]).all(1),np.nan)
        d['lowveg_'+label]=np.where(good,np.isin(vv,[20,30,90,100]).all(1),np.nan)
    metric=[m+'_'+a for m in ['terrain','cover','wood','lowveg'] for a in ['normal','tangent']]
    out=[]
    for (e,state,km),g in d.groupby(['edge','state','km']):
        n=int(g.valid.sum());tot=len(g)
        ok=n>=5 if state=='background' else n>=max(1,math.ceil(tot/2))
        row=dict(edge=e,state=state,km=int(km),valid=n,total=tot,eligible=bool(ok))
        if ok:row.update({m:float(g[m].mean()) for m in metric})
        out.append(row)
    Path('direction_environment.json').write_text(json.dumps(out,allow_nan=False))
    np.savez_compressed('direction_env_transects.npz',coords=xy,height=h,cover=v)
    print(pd.DataFrame(out).groupby(['state','km']).eligible.agg(['size','sum']),flush=True)
if __name__=='__main__':main()
