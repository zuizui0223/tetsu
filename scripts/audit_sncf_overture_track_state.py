#!/usr/bin/env python3
"""France independent operator status vs original worldwide map tags.
No biological or satellite outcome; no global accuracy extrapolation.
"""
import argparse,collections,json,math
from pathlib import Path
import numpy as np
from shapely import wkb
from shapely.geometry import LineString,box
from shapely.ops import transform,unary_union
from shapely.strtree import STRtree
from pyproj import Geod
from audit_sncF_structure_support import URL,SHA,line,state,parts,TF,EQ,FRAME
from audit_europe_closure_sources import get
from build_global_Overture_physical_connector_components_v361 import validate_files,NORMAL_CLASSES
from sample_entire_global_GERS_railkm_WGS84_v368b import stream_source_rails
from audit_global_GERS_connector_position_consistency_v363 import true_WGS84_geodesic_at

G=Geod(ellps="WGS84")
LABELS=("active_candidate","disused","abandoned","ambiguous_or_other")
CATS=(*LABELS,"mixed","unmapped")
RADII=(30,80,150)
RELEVANT={"is_disused","is_abandoned","is_under_construction"}
def flagpieces(row,g):
    if row["class"] not in NORMAL_CLASSES:
        return [("ambiguous_or_other",g)]
    rules=[]
    for r in row.get("rail_flags") or ():
        if not isinstance(r,dict):raise ValueError("invalid rail rule")
        f=set(r.get("values") or ())&RELEVANT
        if not f:continue
        v=r.get("between")
        a,b=(0.,1.) if v is None else map(float,v)
        if not 0<=a<b<=1:raise ValueError("invalid scope")
        rules.append((a,b,f))
    def label(f):
        if "is_under_construction" in f or len(f)>1:return "ambiguous_or_other"
        if "is_disused" in f:return "disused"
        if "is_abandoned" in f:return "abandoned"
        return "active_candidate"
    edges=sorted({0.,1.,*(v for a,b,f in rules for v in (a,b))})
    if len(edges)==2:return [(label(set().union(*(f for a,b,f in rules))),g)]
    coords=list(g.coords)
    ds=[0.]
    for (x,y),(u,v) in zip(coords,coords[1:]):ds.append(ds[-1]+G.inv(x,y,u,v)[2])
    if ds[-1]<=0:raise ValueError("zero length partially scoped line")
    fractions=[x/ds[-1] for x in ds]
    out=[]
    for a,b in zip(edges,edges[1:]):
        mid=(a+b)/2
        f=set().union(*(f for u,v,f in rules if u<=mid<v))
        pts=[true_WGS84_geodesic_at(g,a,G)]+[p for t,p in zip(fractions,coords) if a<t<b]+[true_WGS84_geodesic_at(g,b,G)]
        sub=LineString(pts)
        if sub.length>0:out.append((label(f),sub))
    if not out:raise ValueError("empty scoped output")
    return out

def map_trees(paths):
    qa=collections.Counter();geo=collections.defaultdict(list)
    region=box(-6.1,40.9,10.1,52.1)
    for r in stream_source_rails(paths):
        qa["world_rows"]+=1
        g=wkb.loads(bytes(r["geometry"]))
        if g.is_empty or g.geom_type!="LineString":raise ValueError("invalid original world line")
        if g.bounds[2]-g.bounds[0]>180 or not g.intersects(region):continue
        qa["regional_original_rows"]+=1
        pp=flagpieces(r,g)
        if len(pp)>1:qa["regional_split_scoped_rows"]+=1
        for k,p in pp:
            p=p.intersection(region)
            if p.is_empty:continue
            for z in parts(p):
                if z.length>0:geo[k].append(transform(TF.transform,z));qa["pieces_"+k]+=1
    if qa["world_rows"]!=2054855:raise ValueError("global scan incomplete")
    if not all(geo[k] for k in LABELS[:3]):raise ValueError("expected regional status geometry missing")
    return {k:STRtree(v) for k,v in geo.items()},dict(qa)

def classify(p,trees,r):
    present=tuple(k for k in LABELS if k in trees and len(trees[k].query(p,predicate="dwithin",distance=r)))
    return (present[0] if len(present)==1 else "mixed" if present else "unmapped"),present

def tables(points):
    # code/state as descriptive cluster; all weights within route from 1km midpoint quadrature.
    groups=collections.defaultdict(lambda:collections.defaultdict(collections.Counter))
    for k,c,b,w,m in points:
        groups[k][c][m]+=w
    ans={}
    for k,gg in sorted(groups.items()):
        total=collections.Counter();props=[]
        for v in gg.values():
            total.update(v);n=sum(v.values());props.append([v[m]/n for m in CATS])
        n=sum(total.values())
        ans[k]={"n_line_codes":len(gg),"length_proxy_km":round(n,6),
                "length_weighted_fraction":{m:total[m]/n for m in CATS},
                "code_equal_fraction":dict(zip(CATS,map(float,np.mean(props,axis=0))))}
    return ans

def contrasts(points):
    # Pair only spatial blocks with both official closed categories; no fitting.
    codeblock=collections.defaultdict(collections.Counter)
    for k,c,b,w,m in points:
        if k in ("retained","removed"):codeblock[(k,c,b)][m]+=w
    blocks=collections.defaultdict(list)
    for (k,c,b),v in codeblock.items():
        n=sum(v.values());blocks[(k,b)].append([v["disused"]/n,v["abandoned"]/n,v["unmapped"]/n])
    keep=sorted({b for k,b in blocks if k=="retained"}&{b for k,b in blocks if k=="removed"})
    if not keep:return {"common_blocks":0}
    x=np.array([np.mean(blocks["retained",b],axis=0)-np.mean(blocks["removed",b],axis=0) for b in keep])
    n=len(keep)
    return {"common_blocks":n,"retained_minus_removed_code_block_equal":dict(zip(("disused","abandoned","unmapped"),map(float,x.mean(axis=0)))),
            "leave_one_block_out_ranges":{k:[float(z.min()),float(z.max())] for k,z in zip(("disused","abandoned","unmapped"),((x.sum(axis=0)-x)/(n-1)).T)} if n>1 else None,
            "note":"Descriptive common-block map correspondence, not independent observations or ecological inference."}

def calibration(rows,trees):
    by=collections.defaultdict(list);raw_status=collections.defaultdict(list)
    for r in rows:
        c=str(r["code_ligne"] or "").strip();k=state(r["statut"])
        if not c:raise ValueError("blank code")
        g=line(r)
        if g is not None:
            by[(k,c)].append(g)
            raw_status[(r["statut"],c)].append(g)
    geo={k:unary_union(v) for k,v in by.items()}
    keys=list(geo);reference=STRtree(list(geo.values()))
    panels={str(r):{"all":[],"isolated_reference":[],"presence":collections.defaultdict(collections.Counter)} for r in RADII}
    qa=collections.Counter()
    for (k,c),g in geo.items():
        if k=="uncertain_other":continue
        for ll in parts(g):
            L=ll.length;n=max(1,math.ceil(L/1000))
            for i in range(n):
                p=ll.interpolate((i+.5)*L/n);w=L/n/1000
                x,y=EQ.transform(p.x,p.y);b=(math.floor(x/200000),math.floor(y/200000))
                # Ambiguous adjacent reference states/lines excluded only in fixed sensitivity.
                clean=not any(keys[int(j)]!=(k,c) for j in reference.query(p,predicate="dwithin",distance=500))
                qa["points_"+k]+=1
                qa["isolated_points_"+k]+=clean
                for r in RADII:
                    m,present=classify(p,trees,r);row=(k,c,b,w,m)
                    panels[str(r)]["all"].append(row)
                    if clean:panels[str(r)]["isolated_reference"].append(row)
                    for label in present:panels[str(r)]["presence"][k][label]+=w
    out={}
    for r,p in panels.items():
        a=tables(p["all"]);i=tables(p["isolated_reference"])
        out[r]={"all_reference":a,"isolated_reference_500m":i,"common_block_descriptive":contrasts(p["all"]),
                "any_tag_presence_length_weighted":{k:{m:v/a[k]["length_proxy_km"] for m,v in counter.items()} for k,counter in p["presence"].items()}}
    for k,n in (("active",657),("retained",54),("removed",26)):
        if out["80"]["all_reference"][k]["n_line_codes"]!=n:raise ValueError("reference code census failed replay")
    # Keep the two retained administrative statuses separate in secondary descriptive panel.
    sub=[]
    for (k,c),gg in raw_status.items():
        if state(k)!="retained":continue
        for ll in parts(unary_union(gg)):
            L=ll.length;n=max(1,math.ceil(L/1000))
            for i in range(n):
                p=ll.interpolate((i+.5)*L/n)
                m,_=classify(p,trees,80);sub.append((k,c,None,L/n/1000,m))
    out["retained_status_sensitivity_80m"]=tables(sub)
    return out,dict(qa)

def selftest():
    g=LineString([(2.,48.),(2.01,48.),(2.02,48.)])
    r={"class":"standard_gauge","rail_flags":[{"values":["is_disused"],"between":[0,.5]},{"values":["is_abandoned"],"between":[.75,1]}]}
    assert [k for k,_ in flagpieces(r,g)]==["disused","active_candidate","abandoned"]
    assert abs(sum(G.geometry_length(p) for k,p in flagpieces(r,g))-G.geometry_length(g))<.01
    trees={"disused":STRtree([LineString([(0,0),(1000,0)])]),"abandoned":STRtree([LineString([(0,40),(1000,40)])])}
    from shapely.geometry import Point
    assert classify(Point(500,0),trees,30)[0]=="disused"
    assert classify(Point(500,20),trees,30)[0]=="mixed"
    assert classify(Point(500,100),trees,30)[0]=="unmapped"
def main():
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true")
    for k in ("rail-dir","census","out"):p.add_argument("--"+k,type=Path)
    a=p.parse_args();selftest()
    if a.self_test:return
    raw,receipt=get(URL,{"ressources.data.sncf.com","data.sncf.com"},30_000_000)
    if receipt["sha256"]!=SHA:raise ValueError("original French source digest changed")
    rows=json.loads(raw)
    if len(rows)!=1638:raise ValueError("French original census failed")
    paths=validate_files(a.rail_dir,json.loads(a.census.read_text()))
    trees,qa=map_trees(paths)
    result,refqa=calibration(rows,trees)
    out={"version":"sncf-overture-track-state-calibration-v1","sncf_receipt":receipt,"world_source_qa":qa,"reference_qa":refqa,
         "primary_radius_m":80,"results":result,"limits":["SNCF administrative labels Feb 2026 vs Overture Nov 2026; neither field inspection nor proof of actual train use.",
         "Disused vs abandoned interpretation follows OSM rail tagging; Overture flags are not direct ground truth.",
         "Any nearby map categories are spatial correspondence, not exact segment identity; mixed or unmapped never relabelled as removed.",
         "French operator reference only; no global precision/recall claim, no positive predictive value from a case-selected sample.",
         "1km midpoint proxy, line-code and spatial blocks descriptive; no biological outcome, recovery time or new global trait estimate."]}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,ensure_ascii=False,indent=2,allow_nan=False));print(json.dumps(out,ensure_ascii=False,allow_nan=False),flush=True)
if __name__=="__main__":main()
