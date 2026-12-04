"""Replay the original 537 crossing measurements, adding centre-cover states.

No changed geometry, sampling order, outcome, or WorldCover source.
Output only accepted if every old measurement, support and tile receipt replays.
"""
import argparse
import json
import sys
from pathlib import Path
import numpy as np

import measure_hwi_point_scoped_crossing_edge as old
from analyze_hwi_crossing_habitat_prediction import read_zip

SHA="91e0cc684b16f6cfa23a8fc31ea1ef5845fed44e748fc06c84e316e740849c18"
NEW=("center_built_majority","center_tree_majority")

def measure(tiles,coords):
    v=old.edge.read_classes(tiles,coords*3)
    assert np.array_equal(v[0],v[1]) and np.array_equal(v[1],v[2])
    left=np.isin(v[0,:3],list(old.edge.FOREST)).sum()>=2
    right=np.isin(v[0,6:],list(old.edge.FOREST)).sum()>=2
    m=v[0,3:6]
    out={}
    for d,opening in (("all_open",old.edge.OPEN),("natural_open",old.edge.NAT_OPEN)):
        q=old.edge.classify(v,opening)
        q.update(both_forested=float(left and right),
                 center_built_majority=float((m==50).sum()>=2),
                 center_tree_majority=float(np.isin(m,list(old.edge.FOREST)).sum()>=2))
        out[d]=q
    a,b=out["all_open"],out["natural_open"]
    assert a["center_built_majority"]+a["center_tree_majority"]+b["open_center"]<=1
    return out

def verify(a,b):
    for k in ("version","status","geometry_support","raster_support"):
        assert a[k]==b[k],k
    assert len(a["rows"])==len(b["rows"])==537
    assert a["raster_support"]["complete_boundaries"]==532
    assert a["raster_support"]["active_varying_blocks"]==27
    assert a["tile_receipts"]==b["tile_receipts"],"Source tile receipts changed"
    x={old.key(r["a"],r["b"]):r["status"] for r in a["rows"]}
    y={old.key(r["a"],r["b"]):r["status"] for r in b["rows"]}
    assert set(x)==set(y)
    n=0
    for k in x:
        for c in old.CATS:
            v,w=x[k][c],y[k][c]
            assert set(v)==set(w)
            for name in v:
                if name=="measurement":continue
                assert v[name]==w[name],(name,k,c)
            q,r=v["measurement"],w["measurement"]
            assert (q is None)==(r is None)
            if q is None:continue
            n+=1
            assert set(q)==set(r)
            for d,z in q.items():
                assert set(r[d])==set(z)|set(NEW)
                for name,val in z.items():
                    assert abs(val-r[d][name])<1e-10,(name,k,c)
            a0,b0=r["all_open"],r["natural_open"]
            p=[a0[NEW[0]],b0["open_center"],a0[NEW[1]]]
            assert all(0<=t<=1 for t in p) and sum(p)<=1+1e-10
    return n

def main():
    p=argparse.ArgumentParser()
    for k in ("rail-dir","census","frame","crossings","old-geometry","previous","out"):
        p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    previous=read_zip(a.previous,SHA,"hwi_point_scoped_crossing_edge.json")
    old.single.measure=measure
    sys.argv=[sys.argv[0]]
    for k in ("rail_dir","census","frame","crossings","old_geometry","out"):
        sys.argv.extend(["--"+k.replace("_","-"),str(getattr(a,k))])
    old.main()
    d=json.loads(a.out.read_text())
    n=verify(previous,d)
    d.update(original_measurement_sha256=SHA,original_measurements_replayed=n,
             original_geometry_and_receipts_replayed=True,
             added_centre_fields=list(NEW))
    a.out.write_text(json.dumps(d,allow_nan=False))
    print("CENTRE_REPLAY "+json.dumps({"replayed_status_measurements":n,"support":d["raster_support"],
         "source_tiles":len(d["tile_receipts"])}),flush=True)
if __name__=="__main__":main()
