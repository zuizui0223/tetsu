"""Compare trait composition at equal record counts for the post-fire case and active control."""
import json,random,statistics
from results import CACHE,HERE,load,traits

def run():
    look=traits(CACHE.parent/"timed_cessation");out={}
    for group in ("plants","butterflies"):
        data={(r,y):load(r,y,group) for r in ["ZA_knysna","ZA_bellville"] for y in (2018,2025)}
        n=min(len(p) for pp in data.values() for p in pp)
        out[group]={}
        for metric,mapping in look[group].items():
            rng=random.Random(20261202);deltas=[]
            for _ in range(1000):
                v=[]
                for pp in data.values():
                    ss=[{t[0] for t in rng.sample(p,n)} for p in pp]
                    vv=[[mapping[s] for s in sorted(a) if s in mapping] for a in ss]
                    v.append(statistics.mean(map(statistics.mean,vv)) if min(map(len,vv))>=5 else None)
                if all(a is not None for a in v):deltas.append([v[1]-v[0],v[3]-v[2]])
            out[group][metric]=dict(per_half=n,draws=1000,complete=len(deltas))
            if len(deltas)==1000:
                a,b=map(statistics.mean,zip(*deltas))
                out[group][metric].update(partial_regrowth=a,active=b,relative=a-b)
    (HERE/"trait_comparison.json").write_text(json.dumps(out,indent=1))
    print(out)

if __name__=="__main__":run()
