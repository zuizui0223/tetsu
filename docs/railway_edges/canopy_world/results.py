"""Compute identical-calendar, observer-disjoint overlap in independently selected grid pairs."""
import gzip,json,random,statistics
from pathlib import Path
from community import CACHE,HERE,path_for,divide,halves_score,traits

SETS={"NZ":["NZ_stratford","NZ_otago","NZ_north"],"ZA":["ZA_knysna","ZA_barkly","ZA_bellville"]}
EXTRA=["NZ_wairoa","NZ_dargaville","NZ_south"]
GROUPS=["birds","plants","butterflies"]
YEARS=[2021,2022,2025]

def load(route,y,g):
    d=json.loads((CACHE/(route+"_esri.json")).read_bytes())
    parts=[];n=0
    for x,z in d["pair"]:
        primary=route in {name for names in SETS.values() for name in names}
        folder=path_for(g)
        if g=="birds" and primary:
            folder=CACHE/("archive_atlas" if route.startswith("ZA_") else "gbif_birds_3dates")
        p=folder/f"{x}_{z}_{y}.json.gz"
        if not p.exists():return None
        with gzip.open(p,"rt",encoding="utf8") as f:rows=json.load(f)["records"]
        if route.startswith("ZA_"):rows=[r for r in rows if int(r[2][5:7])<=11]
        if g=="birds":assert len({(r[3],r[0]) for r in rows})==len(rows)
        else:assert len({r[3] for r in rows})==len(rows)
        parts.extend(divide(rows));n+=len(rows)
    return parts

def all_metrics(parts,lookup):
    score=halves_score(parts,lookup)
    return dict(jaccard=score["jaccard"],**{k:v["value"] for k,v in score["traits"].items()})

def changes(table,names,baseline):
    return {name:(table[2025][name]-table[baseline][name]
                  if table[2025][name] is not None and table[baseline][name] is not None else None) for name in names}

def calculate():
    trait=traits(CACHE.parent/"timed_cessation")
    out={"calendar":"NZ eBird on the 5th, 15th and 25th monthly. ZA full-protocol SABAP2 on all January-November dates, cutting off December clearance. Butterflies all dates; vascular plants 15th monthly in the observer-split analysis. Supplementary NZ bird pairs use the 15th.",
         "areas":{},"contrasts":{}}
    data={}
    for route in [r for rs in SETS.values() for r in rs]+EXTRA:
        out["areas"][route]={}
        for g in GROUPS:
            summaries={};lookup=trait.get(g,{})
            for y in ([2018]+YEARS if route in SETS["ZA"] else YEARS):
                parts=load(route,y,g)
                if parts is None:
                    if route not in EXTRA:raise FileNotFoundError((route,g,y))
                    continue
                data[route,g,y]=parts
                summaries[y]=halves_score(parts,lookup)
            out["areas"][route][g]=summaries
    for country,area,baseline in [("NZ",SETS["NZ"],2022),("ZA",SETS["ZA"],2018),("ZA_late",SETS["ZA"],2022)]:
        out["contrasts"][country]={}
        for g in GROUPS:
            lookup=trait.get(g,{})
            cells={r:{y:data[r,g,y] for y in (baseline,2025)} for r in area}
            scores={r:{y:all_metrics(v,lookup) for y,v in d.items()} for r,d in cells.items()}
            metrics=list(scores[area[0]][baseline]);deltas={r:changes(s,metrics,baseline) for r,s in scores.items()}
            minimum=min(len(p) for rows in cells.values() for parts in rows.values() for p in parts)
            # Equalize retained records across all halves, routes and both years per country/group.
            # Raw support gates are applied before thinning; do not censor draws with low richness.
            vals={r:[] for r in area};rng=random.Random(20261202)
            supported=all(s[y]["jaccard"] is not None for s in scores.values() for y in (baseline,2025))
            if supported:
                for i in range(1000):
                    for r in area:
                        v=[]
                        for y in (baseline,2025):
                            ss=[{a[0] for a in rng.sample(p,minimum)} for p in cells[r][y]]
                            v.append(sum(len(ss[a]&ss[b])/len(ss[a]|ss[b]) for a,b in ((0,3),(1,2)))/2)
                        vals[r].append(v[1]-v[0])
            comparisons={}
            for ref in area[1:]:
                diff={k:deltas[area[0]][k]-deltas[ref][k] if deltas[area[0]][k] is not None and deltas[ref][k] is not None else None for k in metrics}
                equal=(statistics.mean(vals[area[0]])-statistics.mean(vals[ref])) if supported else None
                pair_n=minimum if supported else None
                if not supported and diff["jaccard"] is not None:
                    matched=[area[0],ref]
                    pair_n=min(len(p) for r in matched for parts in cells[r].values() for p in parts)
                    dd=[]
                    for i in range(1000):
                        v=[]
                        for r in matched:
                            for y in (baseline,2025):
                                s=[{t[0] for t in rng.sample(p,pair_n)} for p in cells[r][y]]
                                v.append(sum(len(s[a]&s[b])/len(s[a]|s[b]) for a,b in ((0,3),(1,2)))/2)
                        dd.append((v[1]-v[0])-(v[3]-v[2]))
                    equal=statistics.mean(dd)
                comparisons[ref]=dict(raw=diff,rarefied_jaccard=equal,records_per_half=pair_n)
            out["contrasts"][country][g]=dict(baseline=baseline,delta=deltas,relative=comparisons,records_per_half=minimum,draws=1000 if supported else 0,
                    rarefied_delta={r:statistics.mean(v) if v else None for r,v in vals.items()})
    return out

if __name__=="__main__":
    result=calculate()
    (HERE/"communities.json").write_text(json.dumps(result,indent=1))
    for country,groups in result["contrasts"].items():
        for g,d in groups.items():print(country,g,d["delta"],d["relative"],d["records_per_half"])
