"""Length-weighted axial railway orientations in the fixed global HWI cells.
Replay the original 100-km clipping algorithm; geodesic azimuths of
elementary line segments, not endpoint chords. No original coordinates exported.
"""
import argparse,json,math
from collections import defaultdict,Counter
from pathlib import Path
import numpy as np
from pyproj import Transformer,Geod
from shapely.geometry import box
from shapely.ops import transform
from build_global_Overture_physical_connector_components_v361 import validate_files,SOURCE_RELEASE
from sample_entire_global_GERS_railkm_WGS84_v368b import stream_source_rails,seg_m
from aggregate_world_rail_by_status_railstatus import category
from aggregate_entire_world_GERS_rail_100km_200km_grid_v370 import (
    clip_source_line_to_tiles,tile_index,CELL_SIZE_M,X_START,Y_START)
from analyze_hwi_centre_state_annual_bridge import load,FRAME_SHA,YEARS,CATS

STATUS_SHA="7338892461cac193d17460cdefd905de007c63384d49d16ce832c55f3631c3c0"
G=Geod(ellps="WGS84")
FWD=Transformer.from_crs(4326,6933,always_xy=True)
INV=Transformer.from_crs(6933,4326,always_xy=True)
def parts(g):
    if g.geom_type=="LineString" and len(g.coords)>=2 and g.length>0:
        yield g
    elif hasattr(g,"geoms"):
        for q in g.geoms:yield from parts(q)
def tensor(g):
    xy=np.asarray(g.coords)
    a,b,m=G.inv(xy[:-1,0],xy[:-1,1],xy[1:,0],xy[1:,1])
    z,w=np.deg2rad(2*a),np.deg2rad(2*b)
    m=np.abs(m)
    return np.array([m.sum(),np.dot(m,(np.cos(z)+np.cos(w))/2),np.dot(m,(np.sin(z)+np.sin(w))/2)])
def selftest():
    from shapely.geometry import LineString
    n=tensor(LineString([(0,0),(0,1)]));e=tensor(LineString([(0,0),(1,0)]))
    assert abs(n[1]/n[0]-1)<1e-10 and abs(e[1]/e[0]+1)<1e-10
    r=tensor(LineString([(0,1),(0,0)]))
    np.testing.assert_allclose(n,r,atol=1e-8)
    a=[(4,55),(5,55),(5.1,55.1)]
    np.testing.assert_allclose(tensor(LineString(a)),tensor(LineString(a[::-1])),atol=1e-7)
    print("Axial orientation synthetic tests passed",flush=True)
def run(frame,status,rail_dir,census,out):
    selftest()
    f=load(frame,FRAME_SHA,"frozen_hwi_537_frame.json")
    s=load(status,STATUS_SHA,"world_rail_km_by_status_100km_200km.json")
    assert s["source_Overture_release"]==SOURCE_RELEASE
    cells={tuple(r[k]) for r in f["years"][YEARS[0]] for k in ("a","b")}
    assert len(cells)==498
    tiles={(2*i+u,2*j+v) for i,j in cells for u in (0,1) for v in (0,1)}
    known={c:{(r["source_equal_area_grid_ix"],r["source_equal_area_grid_iy"]):r["km"] for r in s["grids_km_by_category_and_width"][c]["200000"]} for c in CATS}
    paths=validate_files(rail_dir,json.loads(census.read_text()))
    agg=defaultdict(lambda:np.zeros(3));qa=Counter()
    for r in stream_source_rails(paths):
        qa["rows"]+=1
        c=category(r)
        if c not in CATS:continue
        qa[c+"_segments"]+=1
        g,L=seg_m(r,G)
        xy=np.asarray(g.coords)
        if np.ptp(xy[:,0])>180:continue
        # EPSG:6933 is separable and monotone over the valid grid.
        xmin,ymin=FWD.transform(float(xy[:,0].min()),float(xy[:,1].min()))
        xmax,ymax=FWD.transform(float(xy[:,0].max()),float(xy[:,1].max()))
        a=tile_index(xmin,ymin);b=tile_index(xmax,ymax)
        if a is None or b is None:continue
        hits=[(i,j) for i in range(a[0],b[0]+1) for j in range(a[1],b[1]+1) if (i,j) in tiles]
        if not hits:continue
        qa["intersecting_bbox"]+=1
        try:
            lengths,_,_=clip_source_line_to_tiles(g,L,FWD,INV,G)
        except ValueError:
            if c=="active_normal":raise
            qa["inactive_clip_error"]+=1;continue
        if a==b:
            t=tensor(g)
            assert abs(t[0]-L)<=max(1e-5,L*1e-9)
            agg[c,(a[0]//2,a[1]//2)]+=t
        else:
            p=transform(FWD.transform,g)
            for i,j in hits:
                expected=lengths.get((i,j),0.)
                if expected<=0:continue
                x=X_START+i*CELL_SIZE_M;y=Y_START+j*CELL_SIZE_M
                cut=p.intersection(box(x,y,x+CELL_SIZE_M,y+CELL_SIZE_M))
                v=sum((tensor(transform(INV.transform,q)) for q in parts(cut)),start=np.zeros(3))
                assert abs(v[0]-expected)<=max(1e-5,expected*1e-9)
                agg[c,(i//2,j//2)]+=v
        if qa["rows"]%250000==0:print(json.dumps({"progress":dict(qa)}),flush=True)
    assert qa["rows"]==2054855
    assert all(qa[c+"_segments"]==s["segments"][c] for c in CATS)
    errors=[];rows=[]
    for k in sorted(cells):
        z={"cell":k,"status":{}}
        for c in CATS:
            v=agg[c,k];ref=known[c].get(k,0.)
            err=abs(v[0]/1000-ref);errors.append(err)
            assert err<=.010001,(k,c,err,ref)
            a,b=(v[1:]/v[0]) if v[0]>0 else (0.,0.)
            assert math.hypot(a,b)<=1+1e-10
            z["status"][c]={"km":float(v[0]/1000),"cos2":float(a),"sin2":float(b),
                "coherence":float(math.hypot(a,b))}
        rows.append(z)
    ans={"version":"hwi-rail-cell-axial-v1","frame_sha256":FRAME_SHA,"status_sha256":STATUS_SHA,
         "source_release":SOURCE_RELEASE,"cells":len(rows),"maximum_km_replay_error":max(errors),
         "qa":dict(qa),"rows":rows,
         "method":"Per original clipped 100km tile, length-weighted cos/sin of twice local geodesic segment endpoint azimuths averaged symmetrically; aggregated to 200km. Includes all mapped conventional status segments, not actual usable corridors. Axial orientation, no raw coordinates exported."}
    out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(ans,indent=2,allow_nan=False))
    print("AXIAL_REPLAY "+json.dumps({k:v for k,v in ans.items() if k!="rows"}),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("frame","status","rail-dir","census","out"):p.add_argument("--"+k,type=Path,required=True)
    run(**vars(p.parse_args()))
