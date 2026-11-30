#!/usr/bin/env python3
"""Source-only feasibility gate for observed host opportunity; no rail outcomes."""
import argparse,csv,hashlib,json,re,math
from collections import Counter,defaultdict
from pathlib import Path
LEP_SHA="6ec35b8a31e96c971aeaa228a48aae9f107c40c33695f0d470aa4382ca6d635b"
LEP_BLOB="b2bc7bd87eca199b62f08ac539660aebc9fbaf79"
HOSTS_BLOB="06749c04bd5b7a754d6f7717a31c01c51357cae8"
EDGE={"edge-associated (strong)","edge-associated (weak)","edge-avoidant (strong)","edge-avoidant (weak)"}
def norm(s):return " ".join(s.strip().lower().split())
def num(s):
    try:v=float(s)
    except (ValueError,TypeError):return None
    return v if math.isfinite(v) else None
def valid_genus(g):return bool(re.fullmatch(r"[A-Za-z][A-Za-z-]*",g.strip()))
def binomial(g,e):return valid_genus(g) and bool(re.fullmatch(r"[a-z][a-z-]*",e.strip()))
def receipt(p,blob,sha=None):
    raw=p.read_bytes()
    observed=hashlib.sha256(raw).hexdigest()
    actual=hashlib.sha1(("blob "+str(len(raw))+"\0").encode()+raw).hexdigest()
    if actual!=blob or sha is not None and sha!=observed:raise ValueError("Frozen source identity mismatch: "+str(p))
    return {"bytes":len(raw),"sha256":observed,"git_blob_sha":actual}
def rows(p):
    with p.open(encoding="utf-8-sig",newline="") as f:
        r=csv.DictReader(f)
        for z in r:
            if None in z or any(v is None for v in z.values()):raise ValueError("CSV row mismatch")
            yield z
def summary(rs):
    return {"n":len(rs),"known_host":sum(r["host"] for r in rs),"known_wing":sum(r["wing"] for r in rs),"known_edge":sum(r["edge"] for r in rs),
            "host_wing":sum(r["host"] and r["wing"] for r in rs),"joint":sum(r["host"] and r["wing"] and r["edge"] for r in rs),
            "hosts_any":sum(r["rows"]>0 for r in rs),"hosts_genus":sum(bool(r["genera"]) for r in rs),"hosts_binomial":sum(bool(r["binomials"]) for r in rs),
            "hosts_binomial_and_joint":sum(r["host"] and r["wing"] and r["edge"] and bool(r["binomials"]) for r in rs),
            "hosts_binomial_and_host_wing":sum(r["host"] and r["wing"] and bool(r["binomials"]) for r in rs)}
def main():
    p=argparse.ArgumentParser()
    for k in ("lep","hosts","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    sources={"lep":receipt(a.lep,LEP_BLOB,LEP_SHA),"hosts":receipt(a.hosts,HOSTS_BLOB)}
    lep=list(rows(a.lep))
    if len(lep)!=12448:raise ValueError("LepTraits row count changed")
    counts=Counter(norm(r["Species"]) for r in lep)
    species={}
    for r in lep:
        s=norm(r["Species"])
        if counts[s]!=1:continue
        h,w=num(r["NumberOfHostplantFamilies"]),num(r["WS_U"])
        species[s]={"family":r["Family"],"host":h is not None and h>=1 and h.is_integer(),"wing":w is not None and 0<w<=31,
                    "edge":norm(r["EdgeAffinity"]) in EDGE,"rows":0,"genera":set(),"binomials":set()}
    n=0
    for r in rows(a.hosts):
        n+=1
        g,e=r["Insect Genus"],r["Insect Species"]
        if not binomial(g,e):continue
        hit=species.get(norm(g+" "+e))
        if hit is None:continue
        hit["rows"]+=1
        g,e=r["Hostplant Genus"],r["Hostplant Species"]
        if valid_genus(g):hit["genera"].add(norm(g))
        if binomial(g,e):hit["binomials"].add(norm(g+" "+e))
    if n!=140485:raise ValueError("HOSTS source row count changed")
    by=defaultdict(list)
    for r in species.values():by[r["family"]].append(r)
    q={"version":"railstatus-butterfly-real-host-intake-v1","source":sources,"lep_rows":len(lep),"hosts_rows":n,
       "duplicate_normalized_names":sum(v>1 for v in counts.values()),"all":summary(list(species.values())),"families":{k:summary(v) for k,v in sorted(by.items())},
       "scope":"Raw normalized exact insect name and syntactically binomial plant-name matches only; not accepted plant taxonomy, iNaturalist coverage, observed host use or occurrence. No geographical rail outcomes."}
    a.out.parent.mkdir(parents=True,exist_ok=True)
    a.out.write_text(json.dumps(q,indent=2,allow_nan=False)+"\n")
    print(json.dumps(q),flush=True)
if __name__=="__main__":main()
