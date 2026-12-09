"""Full January-November species frequencies, including all photo observation dates."""
from concurrent.futures import ThreadPoolExecutor
import json,math
import numpy as np
from community import CACHE,HERE,INAT,TF,TAXA,session
from checklists import URL

ROUTES=("ZA_knysna","ZA_barkly","ZA_bellville")
def inventory(job):
    (x,y),yr,group=job;folder=CACHE/"full_photo_inventory";folder.mkdir(exist_ok=True)
    target=folder/f"{x}_{y}_{yr}_{group}.json"
    if target.exists():return
    w,b=TF.transform(x*2e5-174e5,y*2e5-74e5);e,n=TF.transform((x+1)*2e5-174e5,(y+1)*2e5-74e5)
    params=dict(datasetKey=INAT,year=yr,month="1,11",occurrenceStatus="PRESENT",taxonKey=TAXA[group],hasCoordinate="true",
            coordinateUncertaintyInMeters="0,1000",decimalLatitude=f"{b},{math.nextafter(n,-math.inf)}",
            decimalLongitude=f"{w},{math.nextafter(e,-math.inf)}",facet="speciesKey",facetLimit=500,limit=0)
    freq={};offset=0;s=session();urls=[]
    while True:
        r=s.get(URL,params=dict(params,facetOffset=offset),timeout=60);r.raise_for_status();urls.append(r.url)
        d=r.json();fs=d["facets"][0]["counts"]
        for f in fs:
            assert f["name"] not in freq;freq[f["name"]]=f["count"]
        if len(fs)<500:break
        offset+=len(fs)
    assert sum(freq.values())<=d["count"]
    target.write_text(json.dumps(dict(total=d["count"],freq=freq,urls=urls)))

def run():
    pairs={r:[tuple(c) for c in json.loads((CACHE/(r+"_esri.json")).read_bytes())["pair"]] for r in ROUTES}
    cells={c for pp in pairs.values() for c in pp};years=(2018,2022,2025)
    jobs=[(c,y,g) for c in sorted(cells) for y in years for g in ["plants","butterflies"]]
    with ThreadPoolExecutor(4) as ex:list(ex.map(inventory,jobs))
    out={}
    for g in ["plants","butterflies"]:
        records={}
        for c in cells:
            for y in years:
                path=CACHE/"full_photo_inventory"/f"{c[0]}_{c[1]}_{y}_{g}.json";records[c,y]=json.loads(path.read_bytes())["freq"]
        periods={}
        for pre in (2018,2022):
            ix=[(c,y) for c in sorted(cells) for y in (pre,2025)]
            n=min(sum(records[k].values()) for k in ix);support=n>=10 and all(len(records[k])>=5 for k in ix)
            names=sorted(set.union(*(set(records[k]) for k in ix)));rng=np.random.default_rng(20261202)
            sub={}
            for k in ix:
                counts=np.array([records[k].get(s,0) for s in names],dtype=int)
                if support:sub[k]=rng.multivariate_hypergeometric(counts,n,size=1000)>0
            val={}
            for r,(c1,c2) in pairs.items():
                v={}
                for y in (pre,2025):
                    a,b=records[c1,y],records[c2,y]
                    v[y]=dict(detections=[sum(a.values()),sum(b.values())],n_species=[len(a),len(b)],
                         jaccard=len(a.keys()&b.keys())/len(a.keys()|b.keys()) if a or b else None)
                    if support:
                        u,vv=sub[c1,y],sub[c2,y];v[y]["equal_records_jaccard"]=float(((u&vv).sum(1)/(u|vv).sum(1)).mean())
                val[r]=v
            periods[pre]=dict(records_per_cell=n,three_arm_coverage=support,routes=val)
        out[g]=periods
    (HERE/"full_inventories.json").write_text(json.dumps(out,indent=1))

if __name__=="__main__":run()
