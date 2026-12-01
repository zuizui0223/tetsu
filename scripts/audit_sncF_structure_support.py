#!/usr/bin/env python3
"""Frozen cross-sectional structure-state feasibility only; no ecological outcomes."""
import argparse, collections, hashlib, json, math
from pathlib import Path
from shapely.geometry import shape, box, LineString, MultiLineString
from shapely.ops import transform, unary_union
from shapely.strtree import STRtree
from pyproj import Transformer
from audit_europe_closure_sources import get

URL="https://ressources.data.sncf.com/api/explore/v2.1/catalog/datasets/lignes-par-statut/exports/json"
SHA="21bfa4181f362f9db58b19af2fb79623ec4c7da61e229c0e047dc02bb78732ab"
RETAIN={"Fermée avec maintien en place de la voie","Fermée non déposée (Plus utilisable)"}
REMOVED={"Fermée et déposée (Plus utilisable)"}
ACTIVE={"Exploitée"}
FRAME=box(-6,41,10,52)
TF=Transformer.from_crs(4326,2154,always_xy=True)
EQ=Transformer.from_crs(2154,6933,always_xy=True)
MIN_KM=5.
MIN_PAIRS=20
MIN_BLOCKS=10
def state(s):
    if s in RETAIN:return "retained"
    if s in REMOVED:return "removed"
    if s in ACTIVE:return "active"
    return "uncertain_other"
def line(r):
    x=r["geo_shape"]
    if not isinstance(x,dict):raise ValueError("missing source geometry")
    g=shape(x.get("geometry",x))
    if g.geom_type not in ("LineString","MultiLineString") or g.is_empty or not g.is_valid:raise ValueError("invalid source line")
    b=g.bounds
    if not all(math.isfinite(x) for x in b) or b[0]<-180 or b[2]>180 or b[1]<-90 or b[3]>90:raise ValueError("invalid lon/lat bounds")
    if not FRAME.covers(g):return None
    q=transform(TF.transform,g)
    if not q.is_valid or q.is_empty or q.length<=0:raise ValueError("invalid projected line")
    return q
def parts(g):
    if g.geom_type=="LineString":yield g
    elif hasattr(g,"geoms"):
        for x in g.geoms:yield from parts(x)
def blocks(g,tree):
    total=0.;good=0.;bb=set()
    for ll in parts(g):
        L=ll.length
        n=max(1,math.ceil(L/1000))
        for i in range(n):
            p=ll.interpolate((i+.5)*L/n);total+=L/n/1000
            if tree is not None and len(tree.query(p,predicate="dwithin",distance=500)):continue
            good+=L/n/1000
            x,y=EQ.transform(p.x,p.y)
            bb.add((math.floor(x/200000),math.floor(y/200000)))
    return total,good,bb
def maxmatch(left,right):
    # optimistic one-to-one line-code matching with any common eligible block, not site selection.
    adj={a:sorted(b for b in right if left[a]&right[b] and a!=b) for a in sorted(left)}
    right_match={}
    def visit(a,seen):
        for b in adj[a]:
            if b in seen:continue
            seen.add(b)
            if b not in right_match or visit(right_match[b],seen):
                right_match[b]=a;return True
        return False
    for a in adj:visit(a,set())
    potential_blocks=set()
    for a,bs in adj.items():
        for b in bs:potential_blocks.update(left[a]&right[b])
    return {"max_pairs":len(right_match),"candidate_blocks_upper":len(potential_blocks),"eligible_edges":sum(map(len,adj.values()))}
def audit(rows):
    by=collections.defaultdict(list);qa=collections.Counter()
    for r in rows:
        k=state(r["statut"]);code=str(r["code_ligne"] or "").strip()
        if not code:raise ValueError("missing source line code")
        g=line(r)
        if g is None:qa[k+"_outside_metro_bbox"]+=1;continue
        by[(k,code)].append(g);qa[k+"_valid_shape_rows"]+=1
    geo={(k,c):unary_union(g) for (k,c),g in by.items()}
    comp=[g for (k,c),g in geo.items() if k in ("active","uncertain_other")]
    if not comp:raise ValueError("missing competing routes")
    tree=STRtree(comp)
    support=collections.defaultdict(dict);stats={}
    for k in ("retained","removed","active"):
        vals={c:blocks(g,tree if k!="active" else None) for (kk,c),g in geo.items() if kk==k}
        support[k]={c:b for c,(total,screened,b) in vals.items() if screened>=MIN_KM}
        bs=set().union(*support[k].values()) if support[k] else set()
        stats[k]={"metro_distinct_line_codes":len(vals),"union_length_km":round(sum(v[0] for v in vals.values()),3),
            "screened_length_proxy_km":round(sum(v[1] for v in vals.values()),3),"line_codes_ge5km_before_screen":sum(v[0]>=MIN_KM for v in vals.values()),
            "line_codes_ge5km_after_screen":len(support[k]),"eligible_200km_blocks":len(bs)}
    shared_all={c for k,c in geo if k=="retained"}&{c for k,c in geo if k=="removed"}
    shared=set(support["retained"])&set(support["removed"])
    A={c:b for c,b in support["retained"].items() if c not in shared_all}
    B={c:b for c,b in support["removed"].items() if c not in shared_all}
    match=maxmatch(A,B)
    available_active=set().union(*support["active"].values()) if support["active"] else set()
    match_active=maxmatch({c:b&available_active for c,b in A.items()},{c:b&available_active for c,b in B.items()})
    return {"geometry_qa":dict(qa),"state_geometry":stats,"shared_retained_removed_line_codes_all":len(shared_all),
        "shared_retained_removed_line_codes_eligible":len(shared),"retained_removed_disjoint_code_match_upper":match,
        "match_upper_with_any_active_code_in_same_block":match_active,
        "decision":"insufficient geometry for proposed independent matched contrast" if match["max_pairs"]<MIN_PAIRS or match["candidate_blocks_upper"]<MIN_BLOCKS else "upper bound only, pre-exposure habitat and observation effort not assessed",
        "limits":["Source state as of 2026, no verified cessation date or date of dismantling.",
                   "Metropolitan bounding-box rule, not legal national border or exact track presence.",
                   "Unions by source line code/state; code not necessarily independent actual route or event.",
                   "Closed candidates >=5 km screened using 1km midpoint proxies; potential competing active/other status within 500m excluded.",
                   "Same 200km equal-area block matching upper bound; shared retained/removed codes excluded, active availability is not a unique triple or matching of habitat.",
                   "20 pairs and 10 blocks prospective analyst choices inherited from previous pathway overlap diagnostic, not causal design or biological outcome.",
                   "No species or imagery data; no raw coordinates exported."]}
def selftest():
    assert state("Fermée")=="uncertain_other"
    assert maxmatch({"a":{(0,0)},"b":{(1,0)}},{"c":{(0,0)},"d":{(1,0)}})["max_pairs"]==2
    assert maxmatch({"a":{(0,0)}},{"a":{(0,0)}})["max_pairs"]==0
    g=LineString([(0,0),(6000,0)])
    assert abs(blocks(g,None)[0]-6)<1e-9
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--out",type=Path,default=Path("results/railstatus/sncf_structure_support.json"));a=p.parse_args();selftest()
    if not a.self_test:
        raw,receipt=get(URL,{"ressources.data.sncf.com","data.sncf.com"},30_000_000)
        if receipt["sha256"]!=SHA:raise ValueError("original source byte digest changed")
        rows=json.loads(raw)
        if len(rows)!=1638:raise ValueError("source record count changed")
        out={"version":"sncf-structure-geometry-v1","receipt":receipt,"n_records":len(rows),**audit(rows)}
        a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,ensure_ascii=False,indent=2,allow_nan=False));print(json.dumps(out,ensure_ascii=False,allow_nan=False),flush=True)
