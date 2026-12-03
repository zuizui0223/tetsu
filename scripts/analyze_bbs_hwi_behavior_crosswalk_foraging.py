"""Reproduce the conservative crosswalk and foraging-weighted BBS sensitivity.

Inputs:
  territory_csv: Tobias et al. 2016 data (doi:10.3389/fevo.2016.00074)
  crosswalk_csv: pwilliams0/Bird_biotic_homogenization Data/Raw/Species_names.csv
  elton_txt: EltonTraits (doi:10.1890/13-1917.1), BirdFuncDat.txt
Exact input blob SHAs are in the saved JSON. This is a posthoc sensitivity,
not an independent bird survey, and does not measure local rail use.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
from collections import defaultdict
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits
from analyze_bbs_rail_validation import read, presence, key, complete
from analyze_bbs_hwi_habitat_strata import panel, contrast, interval
from build_bbs_rail_validation import DOCS

RESULT = DOCS / "bbs_hwi_behavior_crosswalk_foraging_results.json"
FORAGE = ("watbelowsurf","wataroundsurf","ground","understory","midhigh","canopy","aerial")


def load(path, expected, encoding, delimiter):
    data = path.read_bytes()
    assert hashlib.sha1(f"blob {len(data)}\0".encode()+data).hexdigest()==expected
    lines=data.decode(encoding).strip().splitlines()
    rows=([line.split("\t") for line in lines] if delimiter=="\t"
          else [next(csv.reader([line])) for line in lines])
    return [dict(zip(rows[0], r)) for r in rows[1:] if len(r)==len(rows[0])]


def run(territory_csv,crosswalk_csv,elton_txt):
    saved=json.loads(RESULT.read_text())
    sha=saved["input_sha"]
    t={r["Species"].strip():(int(r["Territory"]),r["Uncertainty 2"].strip())
       for r in load(territory_csv,sha["territory"],"utf-8-sig",",")
       if r["Territory"].strip() in ("1","2","3")}
    cw=defaultdict(set)
    for r in load(crosswalk_csv,sha["crosswalk"],"utf-8-sig",","):
        if r["Trait_name"].strip():
            cw[r["Scientific_name"].strip()].add(r["Trait_name"].strip())
    e={}
    dup=set()
    for r in load(elton_txt,sha["elton"],"latin-1","\t"):
        try:
            w=np.array([float(r["ForStrat-"+k].strip() or 0) for k in FORAGE])
        except ValueError:
            continue
        if not np.isfinite(w).all() or (w<0).any() or abs(w.sum()-100)>1e-8:
            continue
        s=r["Scientific"].strip()
        if s in e: dup.add(s)
        e[s]=dict(zip(FORAGE,w/100))
    for s in dup: e.pop(s)
    cells=read("bbs_cell_incidences.json.gz")["rows"]
    spp={s for r in cells for g in ("low","high") for s in r[g]}
    exclude=set(saved["audit"]["excluded_split_candidates"])

    def resolve(s,source):
        if s in source: return s
        a=cw[s]
        if s in exclude or len(a)!=1: return None
        v=next(iter(a))
        return v if v in source and v not in spp else None

    tm={s:t[v] for s in spp if (v:=resolve(s,t)) is not None}
    em={s:e[v] for s in spp if (v:=resolve(s,e)) is not None}
    assert len(tm)==376 and len(em)==341
    for g in ("low","high"):
        gs={s for r in cells for s in r[g]}
        assert len(gs.intersection(tm))==saved["audit"]["territory"][g]["exact"]+saved["audit"]["territory"][g]["crosswalk"]
        assert len(gs.intersection(em))==saved["audit"]["foraging"][g]["exact"]+saved["audit"]["foraging"][g]["crosswalk"]

    def forage_weight(s,k):
        v=em.get(s)
        if v is None:return 0.
        if k=="upper":return v["midhigh"]+v["canopy"]
        if k=="lower":return v["ground"]+v["understory"]
        return v[k]

    weights={
        "all":lambda s:1.,
        "territory_matched":lambda s:float(s in tm),
        "yearround":lambda s:float(s in tm and tm[s][0]==3),
        "other":lambda s:float(s in tm and tm[s][0]<3),
        "seasonal":lambda s:float(s in tm and tm[s][0]==2),
        "otherAB":lambda s:float(s in tm and tm[s][0]<3 and tm[s][1] in ("A","B")),
        "forage_matched":lambda s:float(s in em),
    }
    for k in ("ground","understory","upper","aerial","lower"):
        weights[k]=lambda s,k=k:forage_weight(s,k)
        weights[k+"_majority"]=lambda s,k=k:float(forage_weight(s,k)>.5)

    def weighted_sim(a,b,fn,nmin):
        if min(sum(fn(s)>0 for s in a),sum(fn(s)>0 for s in b))<nmin:
            return None
        sh=un=0.
        for s in a.keys()|b.keys():
            p,q,w=a.get(s,0.),b.get(s,0.),fn(s)
            sh+=w*p*q
            un+=w*(p+q-p*q)
        return sh/un if un else None

    det={(tuple(r["cell"]),r["year"]):presence(r) for r in cells}
    rows=[]
    for r in read("bbs_landscape_frame.json.gz")["rows"]:
        edge,year=key(r["edge"]),r["year"]
        if not all((c,year) in det for c in edge):continue
        row=dict(r,edge=edge,block=tuple(r["block"]))
        for f,fn in weights.items():
            for g in ("low","high"):
                row[f+"_"+g]=weighted_sim(*(det[c,year][g] for c in edge),fn,0 if f=="all" else 2)
            a,b=row[f+"_low"],row[f+"_high"]
            row[f]=None if a is None or b is None else a-b
        rows.append(row)
    d=pd.DataFrame(rows)
    def evaluate(fields,targets,diffs=()):
        sub=complete(d,fields)
        p=panel(sub,targets)
        if p.get("status") is None:
            groups=[b for b,n in sub[sub.year.eq(2023)].groupby("block").size().items() if n>1]
            p["paired_differences"]={}
            for a,b in diffs:
                def delta(x):
                    u,v=contrast(x,a),contrast(x,b)
                    return None if u is None or v is None else u-v
                p["paired_differences"][a+"_minus_"+b]=interval(delta(sub),
                    [delta(sub[sub.block.map(lambda x:x!=g)]) for g in groups])
        return p

    result=dict(primary=evaluate(["all"],["all"]),strata={},paired={})
    for f in weights:
        if f!="all":result["strata"][f]=evaluate([f],["all",f,f+"_low",f+"_high"])
    designs=[
        ("territory_direct",["yearround","other","territory_matched"],[("yearround","other")]),
        ("other_vs_matched",["other","territory_matched"],[("other","territory_matched")]),
        ("forage_weighted",["ground","understory","upper","forage_matched"],[("understory","ground"),("understory","upper"),("understory","forage_matched")]),
        ("forage_majority",["ground_majority","understory_majority","upper_majority","forage_matched"],[("understory_majority","ground_majority"),("understory_majority","upper_majority")]),
        ("lower_vs_upper",["lower","upper","forage_matched"],[("lower","upper")]),
    ]
    for name,fields,diffs in designs:
        result["paired"][name]=evaluate(fields,["all",*fields],diffs)

    def check(a,b):
        for k in ("pairs","blocks","informative_blocks","varying_crossing_blocks"):
            assert a["support"][k]==b["support"][k],k
        assert a.get("status")==b.get("status")
        for kind in ("estimates","paired_differences"):
            for k,v in a.get(kind,{}).items():
                w=b[kind][k]
                if v is None:assert w is None
                else:np.testing.assert_allclose(v[0],w[0],atol=1e-8,rtol=0)
    check(result["primary"],saved["primary"])
    for k in ("strata","paired"):
        for f,p in result[k].items():check(p,saved[k][f])
    print(json.dumps(result,indent=2,allow_nan=False))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("territory_csv","crosswalk_csv","elton_txt"):p.add_argument(name,type=Path)
    with threadpool_limits(limits=1):
        run(**vars(p.parse_args()))
