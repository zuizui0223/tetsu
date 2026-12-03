#!/usr/bin/env python3
"""Exploratory trait-stratified reanalysis of the existing BBS incidence capsule.
No changes to the 537-boundary primary manuscript or global model.
"""
import argparse
import hashlib
import json
import math
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

from analyze_bbs_rail_validation import (
    DOCS, YEARS, CONTEXT, CROSS, read, presence, similarity, key, joined,
    complete, support, associations, estimate,
)

GROUPS = ("low_strong", "low_weak", "high_strong", "high_weak")
SOURCE_REF = "153308188d0232574efaab19a53a1c27fb20b5ad"
SOURCE_BLOB = "50c244a773a5ba26193b3eb2e3d3495e32282111"
AVONET_MD5 = "1445afdcfb6df784010c2ca034544bc8"
def require(test, why):
    if not test:
        raise ValueError(why)

def name(s):
    return " ".join(str(s).replace("_", " ").split()).casefold()

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def read_traits(workbook, avonet, observed):
    raw=workbook.read_bytes()
    require(hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()==SOURCE_BLOB,
            "Sheard workbook Git blob mismatch")
    require(hashlib.md5(avonet.read_bytes()).hexdigest()==AVONET_MD5,"AVONET source mismatch")
    tr=pd.read_excel(workbook,sheet_name="speciesdata",usecols=["Species name","IUCN name","Territoriality"])
    meta=pd.read_excel(workbook,sheet_name="metadata")
    print("TERRITORIALITY_METADATA "+json.dumps(meta[meta.iloc[:,0].astype(str).eq("Territoriality")].fillna("").to_dict("records")),flush=True)
    require(len(tr)==10338,"Unexpected Sheard species count")
    labels=tr["Territoriality"].dropna().astype(str).str.strip().str.lower()
    print("SOURCE_LABELS "+json.dumps(labels.value_counts().to_dict()),flush=True)
    require(set(labels)=={"strong","weak","none"},"Unexpected source categories")
    # Exact names in either of the two published taxonomy columns. If multiple rows
    # give discordant values, retain as unresolved; no fuzzy/genus imputation.
    lookup=defaultdict(set)
    for row in tr.itertuples(index=False,name=None):
        s,i,t=row
        t=str(t).strip().lower()
        if t not in ("strong","weak","none"):
            continue
        # The frozen target is year-round defense versus all other species.
        t="strong" if t=="strong" else "weak"
        for n in (s,i):
            if pd.notna(n):
                lookup[name(n)].add(t)
    av=pd.read_excel(avonet,sheet_name="AVONET1_BirdLife",usecols=[
        "Species1","Hand-Wing.Index","Habitat.Density","Migration","Family1","Order1"])
    require(not av.Species1.duplicated().any(),"Duplicate AVONET name")
    av=av.set_index("Species1")
    result={}
    unmatched={}
    for species,h in sorted(observed.items()):
        vals=lookup.get(name(species),set())
        require(species in av.index,"BBS species absent in original AVONET: "+species)
        a=av.loc[species]
        require(("low" if a["Hand-Wing.Index"]<21 else "high")==h,"HWI classification changed")
        if len(vals)!=1:
            unmatched[species]="ambiguous" if vals else "unmatched"
            continue
        t=next(iter(vals))
        density=a["Habitat.Density"];migration=a["Migration"]
        result[species]={"hwi":h,"territory":t,"group":h+"_"+t,
                         "stratum":(int(density),int(migration)) if density in (1,2,3) and migration in (1,2,3) else None,
                         "family":str(a["Family1"]),"order":str(a["Order1"])}
    return result,unmatched,labels.value_counts().to_dict()

def flatten(row):
    d=presence(row)
    require(not set(d["low"])&set(d["high"]),"Duplicate species across HWI groups")
    return {**d["low"],**d["high"]}

def contrast(j):
    a,b,c,d=(j[g] for g in GROUPS)
    return dict(j, territory_within_low=a-b, territory_within_high=c-d,
        hwi_within_strong=a-c,hwi_within_weak=b-d,
        hwi_x_territory=(a-c)-(b-d))

def weights_for(pairs, trait, family=False):
    # weights use only minimum endpoint expected richness, never rail status
    # or the pairwise overlap. The same weights apply to all four groups/years.
    strata={((x["stratum"],x["family"]) if family else x["stratum"])
            for x in trait.values() if x["stratum"] is not None}
    result={}
    for s in sorted(strata):
        members={g:{n for n,x in trait.items() if x["group"]==g and
                  ((x["stratum"],x["family"]) if family else x["stratum"])==s} for g in GROUPS}
        minimum=min(sum(p.get(n,0) for n in members[g]) for y in YEARS for p in pairs[y] for g in GROUPS)
        if minimum>=1.0:
            result[s]=(minimum,members)
    return result

def metric(a,b,members):
    pa={n:v for n,v in a.items() if n in members}
    pb={n:v for n,v in b.items() if n in members}
    return similarity(pa,pb)

def compute(frame, det, trait):
    rows=defaultdict(list)
    gs={g:{n for n,x in trait.items() if x["group"]==g} for g in GROUPS}
    hs={h:{n for n,x in trait.items() if x["hwi"]==h} for h in ("low","high")}
    for edge, group in frame.groupby("edge",sort=False):
        pairs={int(z.year):tuple(det[c,int(z.year)] for c in edge) for z in group.itertuples()}
        require(set(pairs)==set(YEARS),"Year support changed")
        pooled={y:{g:metric(*pairs[y],gs[g]) for g in GROUPS} for y in YEARS}
        # Primary eligibility: nonempty expected unions in all four groups, all years.
        if any(v is None for j in pooled.values() for v in j.values()):
            continue
        strict=min(sum(p.get(n,0) for n in gs[g]) for y in YEARS for p in pairs[y] for g in GROUPS)>=1
        stratum_weights=weights_for(pairs,trait)
        family_weights=weights_for(pairs,trait,family=True)
        for rec in group.to_dict("records"):
            y=int(rec["year"])
            a,b=pairs[y]
            out=dict(rec)
            out.update(contrast(pooled[y]))
            out.update(hwi_matched=metric(a,b,hs["low"])-metric(a,b,hs["high"]))
            rows["four_group_nonempty_union"].append(out)
            if strict:
                rows["four_group_endpoint_min1"].append(out)
            for label,sw in (("habitat_migration_standardized",stratum_weights),
                             ("habitat_migration_family_standardized",family_weights)):
                if not sw:
                    continue
                total=sum(w for w,_ in sw.values())
                j={g:sum(w*metric(a,b,mem[g]) for w,mem in sw.values())/total for g in GROUPS}
                rows[label].append(dict(out,**contrast(j),n_common_strata=len(sw)))
    return rows

def analyze(rows):
    targets=[*GROUPS,"territory_within_low","territory_within_high","hwi_within_strong",
             "hwi_within_weak","hwi_x_territory","hwi_matched","bbs_difference"]
    if not rows:
        return {"status":"not_estimable","edges":0,"reason":"No common support"}
    d=pd.DataFrame(rows)
    sup=support(d)
    # Predeclared support floor; report diagnostics even if the estimate is blocked.
    if sup["edges"]<30 or sup["informative_blocks"]<8 or min(sup["varying_crossing_blocks"].values())<3:
        return {"status":"not_estimable","support":sup,"reason":"Frozen spatial/crossing support gate"}
    if estimate(d, CONTEXT, CROSS, targets) is None:
        return {"status":"not_estimable","support":sup,"reason":"Original design has insufficient rank"}
    fit=associations(d,CONTEXT,CROSS,targets,lambda v:np.vstack([v,v[0]-v[1]]))
    return {"status":"estimated","support":sup,"terms":["active","inactive","active_minus_inactive"],"effects":fit,
            "common_strata_per_row":d.n_common_strata.describe().to_dict() if "n_common_strata" in d else None}

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--sheard",type=Path,required=True)
    p.add_argument("--avonet",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    frame,_=joined()
    base=complete(frame,["bbs_difference"])
    require(support(base)["edges"]==182,"Original BBS geography changed")
    ref=json.loads((DOCS/"bbs_rail_validation.json").read_text())["primary"]["associations"]["bbs_difference"]
    check=associations(base,CONTEXT,CROSS,["bbs_difference"],lambda v:np.vstack([v,v[0]-v[1]]))
    for orig,new in zip(ref,check["bbs_difference"]):
        require(abs(orig["estimate"]-new["estimate"])<1e-8 and np.allclose(orig["interval"],new["interval"],rtol=0,atol=1e-8),"Original BBS replay mismatch")
    cells=read("bbs_cell_incidences.json.gz")["rows"]
    focal={(c,int(r.year)) for r in base.itertuples() for c in r.edge}
    cells=[c for c in cells if (tuple(c["cell"]),int(c["year"])) in focal]
    det={(tuple(r["cell"]),int(r["year"])):flatten(r) for r in cells}
    observed={}
    incidences=Counter()
    for r in cells:
        for h in ("low","high"):
            for n,v in r[h].items():
                require(observed.setdefault(n,h)==h,"HWI label changes")
                incidences[n]+=v
    trait,unmatched,labels=read_traits(a.sheard,a.avonet,observed)
    rows=compute(base,det,trait)
    panels={k:analyze(rows.get(k,[])) for k in ("four_group_nonempty_union","four_group_endpoint_min1","habitat_migration_standardized","habitat_migration_family_standardized")}
    audit={"species":len(observed),"matched_species":len(trait),"matched_fraction":len(trait)/len(observed),
           "matched_route_incidences":sum(incidences[n] for n in trait),"all_route_incidences":sum(incidences.values()),
           "unmatched":unmatched,"source_labels":labels,"species_by_group":dict(Counter(x["group"] for x in trait.values())),
           "incidences_by_group":{g:sum(incidences[n] for n,x in trait.items() if x["group"]==g) for g in GROUPS},
           "species_by_group_and_habitat_migration":{str(k):v for k,v in Counter((x["group"],x["stratum"]) for x in trait.values()).items()}}
    result={"status":"completed","scope":"BBS only; exploratory follow-up; no global species re-scan, no direct predation or territory maps",
      "source":{"sheard_doi":"10.5281/zenodo.3832215","sheard_ref":SOURCE_REF,"sheard_sha256":sha(a.sheard),"avonet_sha256":sha(a.avonet),
        "capsules":{k:sha(DOCS/k) for k in ("bbs_cell_incidences.json.gz","bbs_landscape_frame.json.gz","plant_bird_bridge_inputs.json.gz")}},
      "original_bbs_replay":check,"original_support":support(base),"trait_audit":audit,"panels":panels,
      "primary_contrast":"active-minus-inactive coefficient of strong-minus-weak territoriality within low HWI; HWI x territoriality is direct difference of HWI contrasts across territory groups",
      "limits":["strong means year-round territoriality, weak combines weak/seasonal/nonterritorial","matched species and overlap-selected samples differ from original; compare original HWI on identical support","standardized strata can be sparse; do not change thresholds after results","correlational assemblage sharing; not territory size, individual movement, or predation"]}
    a.out.parent.mkdir(parents=True,exist_ok=True)
    a.out.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("TERRITORY_RESULTS "+json.dumps(result,allow_nan=False),flush=True)

if __name__=="__main__":
    main()
