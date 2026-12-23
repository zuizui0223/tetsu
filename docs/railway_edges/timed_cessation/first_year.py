"""Season-aligned two pre-years and first 12 months starting on the verified stop date."""
import argparse
from datetime import date
import json
from pathlib import Path
import random
from compare import DRAWS, divide, halves_score, jac, source, traits
from observations import REGIONS,YEARS,HERE

ONSET={"ES":date(2021,1,8),"JP":date(2019,4,1),"SK":date(2018,4,1)}


def run(cache,area,group,maps):
    onset=ONSET[area]
    limits=[onset.replace(year=onset.year+i).isoformat() for i in (-2,-1,0,1)]
    labels=["previous","before","first12"]
    result={}
    halves={}
    for role in ("stop","live"):
        rows=[]
        for c in REGIONS[area+"_"+role]:
            parts=[YEARS[area][0],(onset.year,),YEARS[area][1]]
            rows.append([r for period in parts for r in source(cache,area,c,period,group)])
        result[role]={}
        for label,a,b in zip(labels,limits,limits[1:]):
            four=[p for cell in rows for p in divide([r for r in cell if a<=r[2]<b])]
            halves[role,label]=four
            result[role][label]=halves_score(four,maps)
    def changes(a,b):
        cells=[result[r][p] for r in ("stop","live") for p in (a,b)]
        out={}
        for metric in ("jaccard",*maps):
            v=[c["jaccard"] if metric=="jaccard" else c["traits"][metric]["value"] for c in cells]
            out[metric]=(v[1]-v[0])-(v[3]-v[2]) if None not in v else None
        return out
    equal=None
    if changes("before","first12")["jaccard"] is not None:
        eligible={k:parts for k,parts in halves.items() if k[1]!="previous"}
        n=min(len(p) for parts in eligible.values() for p in parts)
        rng=random.Random(20261202)
        sums={k:0 for k in eligible}
        for _ in range(DRAWS):
            for k,parts in eligible.items():
                s=[{r[0] for r in rng.sample(p,n)} for p in parts]
                sums[k]+=(jac(s[0],s[3])+jac(s[1],s[2]))/2
        change=(sums["stop","first12"]-sums["stop","before"]-sums["live","first12"]+sums["live","before"])/DRAWS
        equal=dict(n_per_half=n,change=change)
    return dict(limits=limits,periods=result,previous_to_before=changes("previous","before"),
                before_to_first12=changes("before","first12"),equal_record_jaccard=equal)


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--cache",type=Path,required=True)
    args=ap.parse_args()
    look=traits(args.cache)
    out={}
    for area in ONSET:
        groups=["eBird","plants","butterflies"]+(["low"] if area=="ES" else [])
        out[area]={g:run(args.cache,area,g,look.get(g,{})) for g in groups}
    (HERE/"first_12_months.json").write_text(json.dumps(out,indent=2))
