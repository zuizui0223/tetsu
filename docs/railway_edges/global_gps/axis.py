"""Conditional rail-axis screen for linked low-HWI tracks. Both observed and rotated endpoints
must lie within 250 m of the same rail feature nearest the step midpoint."""
import numpy as np
import pandas as pd
import shapely
from annotate import tile,index
from low_overlap import con,out
q=con.sql("""with prior as (
 select *,lag(time) over w t0,lag(lon) over w x0,lag(lat) over w y0,lag(near) over w n0
 from unified window w as (partition by linked order by time)),
 seq as (select *,epoch(time-t0) sec,12742000*asin(sqrt(least(1.0,pow(sin(radians(lat-y0)/2),2)+cos(radians(lat))*cos(radians(y0))*pow(sin(radians(lon-x0)/2),2)))) chord from prior
 where near and n0)
 select linked,t.species,lon,lat,x0,y0,chord from seq join tracks t on t.id=linked where sec between 5 and 300 and chord between 50 and 1000 and chord/nullif(sec,0) between 3 and 35""").df()
rows=[]
for k,g in q.groupby(tile((q.lon+q.x0)/2,(q.lat+q.y0)/2)):
 tree,tr=index(int(k))
 if tree is None:continue
 x0,y0=tr.transform(g.x0,g.y0);x1,y1=tr.transform(g.lon,g.lat)
 x=(x0+x1)*.5;y=(y0+y1)*.5
 mid=shapely.points(x,y);ii=tree.nearest(mid);lines=tree.geometries[ii]
 keep=(shapely.distance(lines,shapely.points(x0,y0))<=250)&(shapely.distance(lines,shapely.points(x1,y1))<=250)
 # The reference tangent is the axis of the nearest 20 m of the mapped line.
 t=shapely.line_locate_point(lines,mid); length=shapely.length(lines)
 a=shapely.line_interpolate_point(lines,np.maximum(0,t-10));b=shapely.line_interpolate_point(lines,np.minimum(length,t+10))
 dx=shapely.get_x(b)-shapely.get_x(a);dy=shapely.get_y(b)-shapely.get_y(a)
 keep &= np.hypot(dx,dy)>1
 angle=np.arctan2(dy,dx);flight=np.arctan2(y1-y0,x1-x0)
 half=np.hypot(x1-x0,y1-y0)/2;obs=np.cos(2*(flight-angle))
 available=np.zeros(len(g));total=np.zeros(len(g))
 for rot in np.arange(0,np.pi,np.pi/36):
  # Rotation grid is relative to the observed axis and always includes the actual step.
  h=flight+rot;rx=half*np.cos(h);ry=half*np.sin(h)
  ok=(shapely.distance(lines,shapely.points(x-rx,y-ry))<=250+1e-7)&(shapely.distance(lines,shapely.points(x+rx,y+ry))<=250+1e-7)
  available+=ok;total+=ok*np.cos(2*(h-angle))
 keep &= available>=2
 v=g.loc[keep,['linked','species']].copy()
 v['excess']=obs[keep]-total[keep]/available[keep];v['observed']=obs[keep];v['expected']=total[keep]/available[keep]
 rows.append(v)
df=pd.concat(rows)
by=df.groupby(['species','linked'],as_index=False).agg(steps=('excess','size'),observed=('observed','mean'),expected=('expected','mean'),excess=('excess','mean'))
by.to_csv(out/'low_hwi_axis_by_track.csv',index=False)
res=[]
for sp,v in by.groupby('species'):
 vals=v.excess.to_numpy();boot=np.random.default_rng(4561).choice(vals,size=(10000,len(vals)),replace=True).mean(axis=1)
 res.append(dict(species=sp,tracks=len(vals),steps=v.steps.sum(),positive_tracks=(vals>0).sum(),individual_equal_excess=vals.mean(),ci_lower=np.quantile(boot,.025),ci_upper=np.quantile(boot,.975),median_steps=v.steps.median()))
pd.DataFrame(res).to_csv(out/'low_hwi_axis.csv',index=False)
print(res)
