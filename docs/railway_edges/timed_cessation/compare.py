"""Compute observer-disjoint community overlap and trait composition by event and period."""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
import io
import json
import math
from pathlib import Path
import random
import shlex
import statistics
import zipfile

import requests
from observations import HERE, REGIONS, YEARS

TRAIT_FILES = {
    "life": ("https://ndownloader.figshare.com/files/37005529","37005529","83b23e7874d73387a0c24aeae3e2931c50ec7c78cad52ff26cdfc99d1b6623b1"),
    "height": ("https://ndownloader.figshare.com/files/45643398","45643398","e1684d5d97dfc99980a7fb29391ef32467f093e80fc03dcb7a95363dcba2d3f0"),
    "butterflies": ("https://raw.githubusercontent.com/RiesLabGU/LepTraits/f73317d28b38f80923ad8e02cc06d35f5c16ed1f/consensus/consensus.csv",
                    "LepTraits.csv","6ec35b8a31e96c971aeaa228a48aae9f107c40c33695f0d470aa4382ca6d635b")}
LABELS=("pre","early","late")
DRAWS=2000


def traits(cache):
    raw={}
    for k,(url,name,sha) in TRAIT_FILES.items():
        path=cache/name
        if not path.exists():
            r=requests.get(url,timeout=90)
            r.raise_for_status()
            path.write_bytes(r.content)
        raw[k]=path.read_bytes()
        assert hashlib.sha256(raw[k]).hexdigest()==sha
    life=list(csv.DictReader(io.StringIO(raw["life"].decode("utf-8-sig"))))
    freq=Counter(r["Accepted Name"].lower().strip() for r in life)
    wood={r["Accepted Name"].lower().strip():int(r["Woodiness"].lower()=="woody") for r in life
          if r["Woodiness"].lower() in ("non-woody","woody") and freq[r["Accepted Name"].lower().strip()]==1
          and not (r["Woodiness"].lower()=="woody" and r["LifeCycle"].lower()=="annual")}
    height={}
    with zipfile.ZipFile(io.BytesIO(raw["height"])) as z:
        lines=z.read("Data/AllTraits.txt").decode("utf-8-sig").splitlines()
    idx=shlex.split(lines[0]).index("ph")+1
    all_height=[]
    for line in lines[1:]:
        r=shlex.split(line)
        name=r[0].replace("_"," ").lower()
        if r[idx]!="NA":
            h=float(r[idx])
            assert math.isfinite(h)
            all_height.append(h)
            if wood.get(name)==0:
                height[name]=h
    assert len(all_height)==13438 and abs(statistics.stdev(all_height)-1)<.001
    lep=list(csv.DictReader(io.StringIO(raw["butterflies"].decode("utf-8-sig"))))
    freq=Counter(r["Species"].lower().strip() for r in lep)
    edge={}
    for r in lep:
        n=r["Species"].lower().strip()
        v=r["EdgeAffinity"].lower().strip()
        if freq[n]==1 and v in ("edge-associated (strong)","edge-associated (weak)","edge-avoidant (strong)","edge-avoidant (weak)"):
            edge[n]=int(v.startswith("edge-associated"))
    assert len(height)>1000 and len(edge)>100
    return dict(plants=dict(scaled_height_nonwoody=height,woody_fraction=wood),butterflies=dict(edge_fraction=edge))


def read(p):
    with gzip.open(p,"rt",encoding="utf8") as f:
        return json.load(f)


def source(cache,area,cell,ys,group):
    if group=="eBird":
        folder={"ES":"ebird_es_day15","JP":"checklists","SK":"checklists_sanko"}[area]
        return [v for y in ys for v in read(cache/folder/("%s_%s_%s.json.gz"%(*cell,y)))["records"]]
    name=group
    if group=="butterflies" or (area=="JP" and group=="plants"):
        name+="_all"
    key="_".join(map(str,(*cell,*ys,name)))
    return list(read(cache/"records"/(key+".json.gz"))["records"].values())


def divide(rows):
    ordered=sorted(rows)
    return [[r for r in ordered if int(r[1][:2],16)%2==half] for half in (0,1)]


def jac(a,b):
    return len(a&b)/len(a|b)


def halves_score(parts,maps):
    species=[{v[0] for v in p} for p in parts]
    counts=[[len(p),len({v[1] for v in p}),len(names)] for p,names in zip(parts,species)]
    good=all(n>=10 and o>=3 and s>=5 for n,o,s in counts)
    score=(jac(species[0],species[3])+jac(species[1],species[2]))/2 if good else None
    tr={}
    for name,look in maps.items():
        vals=[[look[n] for n in sorted(ss) if n in look] for ss in species]
        usable=good and min(map(len,vals))>=5
        tr[name]=dict(n_known=list(map(len,vals)),
                      value=statistics.mean(map(statistics.mean,vals)) if usable else None)
    return dict(counts=counts,jaccard=score,traits=tr)


def did(pre,post,metric):
    s0,c0=pre
    s1,c1=post
    v=[metric(v) for v in (s0,s1,c0,c1)]
    return (v[1]-v[0])-(v[3]-v[2]) if all(i is not None for i in v) else None


def compare(cache,area,group,look):
    periods=YEARS[area]
    maps=look.get(group,{})
    data={}
    scores={}
    prelines={}
    for role in ("stop","live"):
        k=area+"_"+role
        scores[role]={}
        for label,ys in zip(LABELS,periods):
            cells=[source(cache,area,c,ys,group) for c in REGIONS[k]]
            parts=[v for rows in cells for v in divide(rows)]
            data[role,label]=parts
            scores[role][label]=halves_score(parts,maps)
            if label=="pre":
                prelines[role]={str(y):halves_score([v for rows in cells for v in divide(
                    [r for r in rows if r[2].startswith(str(y))])],{}) for y in ys}
    metrics=dict(jaccard=lambda r:r["jaccard"])
    metrics.update({k:lambda r,k=k:r["traits"][k]["value"] for k in maps})
    diff={}
    for a,b in (("pre","early"),("pre","late"),("early","late")):
        before=[scores[r][a] for r in ("stop","live")]
        after=[scores[r][b] for r in ("stop","live")]
        diff[a+"_"+b]={m:did(before,after,f) for m,f in metrics.items()}
    minimum=min(len(p) for parts in data.values() for p in parts)
    rare=None
    rare_traits={}
    if all(r["jaccard"] is not None for phases in scores.values() for r in phases.values()):
        rng=random.Random(20261202)
        sums=Counter()
        for _ in range(DRAWS):
            for key,parts in data.items():
                s=[{r[0] for r in rng.sample(p,minimum)} for p in parts]
                sums[key]+=(jac(s[0],s[3])+jac(s[1],s[2]))/2
        av={r:{l:sums[r,l]/DRAWS for l in LABELS} for r in ("stop","live")}
        rare=dict(records_per_half=minimum,iterations=DRAWS,means=av,
                  changes={l:(av["stop"][l]-av["stop"]["pre"])-(av["live"][l]-av["live"]["pre"]) for l in LABELS[1:]})
    for trait,values in maps.items():
        if any(s["traits"][trait]["value"] is None for route in scores.values() for s in route.values()):
            continue
        known={k:[[r[0] for r in part if r[0] in values] for part in parts] for k,parts in data.items()}
        n=min(len(part) for four in known.values() for part in four)
        rng=random.Random(20261202)
        sums=Counter()
        for _ in range(DRAWS):
            for k,four in known.items():
                means=[statistics.mean(values[s] for s in sorted(set(rng.sample(part,n)))) for part in four]
                sums[k]+=statistics.mean(means)
        av={r:{l:sums[r,l]/DRAWS for l in LABELS} for r in ("stop","live")}
        rare_traits[trait]=dict(known_records_per_half=n,means=av,changes={
            l:(av["stop"][l]-av["stop"]["pre"])-(av["live"][l]-av["live"]["pre"]) for l in LABELS[1:]})
    return dict(rows=sum(len(p) for v in data.values() for p in v),scores=scores,change_difference=diff,
                equal_record_jaccard=rare,equal_record_traits=rare_traits,annual_pre=prelines)


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--cache",type=Path,required=True)
    ap.add_argument("--areas",nargs="+",default=["ES","JP","SK"])
    ap.add_argument("--groups",nargs="+",default=["low","eBird","plants","butterflies"])
    args=ap.parse_args()
    look=traits(args.cache)
    for area in args.areas:
        for group in args.groups:
            res=compare(args.cache,area,group,look)
            (HERE/f"result_{area}_{group}.json").write_text(json.dumps(res,indent=2))
            print(area,group,res["rows"],res["change_difference"],res["equal_record_jaccard"] and res["equal_record_jaccard"]["changes"],flush=True)
