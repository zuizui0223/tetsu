"""Full-source European breeding-bird distance decay, independent of BBS.

Use the pinned EBCC first atlas and/or the 2019–21 STOC archive. Expand the
previous Europe plant-overlap sample to every eligible source grid cell.
Never select by HWI outcome, railway availability, or previous plant overlap.
No modern railway interpretation for the historical atlas.
"""
import argparse,hashlib,json,gzip,math
from pathlib import Path
from collections import defaultdict
from itertools import combinations
import numpy as np
import pandas as pd
from scipy.stats import t
from threadpoolctl import threadpool_limits
from analyze_hwi_rail_axial_orientation import direction,endpoint_fit,DIST
from analyze_bbs_rail_validation import presence,similarity
from analyze_hwi_centre_state_annual_bridge import summ
from check_european_breeding_surveys import atlas,french,ARCHIVE_SHA256
CAPSULE_SHA="cf6fdd1f1c03b679501b66a1a8670230864b4250"
AVONET_MD5="1445afdcfb6df784010c2ca034544bc8"
GRID_WIDTH=200000
MAX_KM=600
MIN_PAIRS=100
MIN_BLOCKS=8
def digest(p,algorithm):
    h=hashlib.new(algorithm)
    with p.open("rb") as f:
        for b in iter(lambda:f.read(4*1024*1024),b""):h.update(b)
    return h.hexdigest()
def block(c):
    return (math.floor((-17400000+(c[0]+.5)*GRID_WIDTH)/1e6),
            math.floor((-7400000+(c[1]+.5)*GRID_WIDTH)/1e6))
def cell_key(r):return tuple(r["cell"]),r["year"]
def replay(new,old):
    a={cell_key(r):r for r in new["rows"]}
    for r in old["rows"]:
        k=cell_key(r)
        assert k in a,("previous eligible cell missing",k)
        assert {**a[k],"cell":list(a[k]["cell"])}==r,("previous incidence changed",k)
    return len(old["rows"])
def pairs(data,excluded_blocks=()):
    by=defaultdict(set)
    for r in data["rows"]:
        if r["routes"]>=2:by[tuple(r["cell"])].add(r["year"])
    years=sorted({r["year"] for r in data["rows"]})
    cells={k for k,ys in by.items() if ys==set(years) and block(k) not in excluded_blocks}
    det={cell_key(r):presence(r) for r in data["rows"] if tuple(r["cell"]) in cells and r["routes"]>=2}
    groups=defaultdict(list)
    for c in sorted(cells):groups[block(c)].append(c)
    rows=[]
    for b,cs in sorted(groups.items()):
        for a,c in combinations(cs,2):
            z=direction(a,c)
            if z["km"]>MAX_KM:continue
            rr=[]
            for y in years:
                x,j=det[a,y],det[c,y]
                lo,hi=(similarity(x[g],j[g]) for g in ("low","high"))
                if lo is None or hi is None:break
                rr.append(dict(a=a,b=c,block=b,year=y,low=lo,high=hi,difference=lo-hi,**z))
            if len(rr)==len(years):rows.extend(rr)
    return rows,years,len(cells)
def estimate(rows,years):
    one=[r for r in rows if r["year"]==years[0]]
    groups=defaultdict(list)
    for r in one:groups[r["block"]].append(r)
    result={"pairs":len(one),"blocks":len(groups),"used_cells":len({r[k] for r in one for k in ("a","b")}),
            "block_sizes":sorted(map(len,groups.values()),reverse=True),
            "distance_km_quantiles":np.quantile([r["km"] for r in one],[0,.25,.5,.75,1]).tolist() if one else None}
    if len(one)<MIN_PAIRS or len(groups)<MIN_BLOCKS:return dict(result,status="insufficient pairs or independent spatial blocks")
    c=np.array([math.log(2) if k=="log_dist" else 0. for k in DIST])
    result["effects"]={}
    for target in ("low","high","difference"):
        fits=[endpoint_fit([r for r in rows if r["year"]==y],DIST,target) for y in years]
        if any(r is None for r in fits):
            result["effects"][target]={"status":"rank deficient"};continue
        keys=fits[0][2];assert all(r[2]==keys for r in fits)
        info=[]
        for r in fits:
            cc=c/r[5];q=r[4]@cc
            v=np.einsum("i,bij,j->b",q,r[3],q)/float(cc@q)
            assert abs(v.sum()-1)<1e-8
            info.append([int((v>1e-8).sum()),float(1/(v@v))])
        if min(v[0] for v in info)<MIN_BLOCKS:
            result["effects"][target]={"status":"insufficient contrast information","information":info};continue
        est=summ(np.array([c@r[0] for r in fits]),np.stack([r[1]@c for r in fits]),keys)
        h=t.ppf(.975,min(v[0] for v in info)-1)*est["se"]
        est.update(t_interval95=[est["estimate"]-h,est["estimate"]+h],information=info)
        if target=="difference":
            loo=[]
            for k in keys:
                ff=[endpoint_fit([r for r in rows if r["year"]==y and r["block"]!=k],DIST,target) for y in years]
                if all(r is not None for r in ff):loo.append(float(np.mean([c@r[0] for r in ff])))
            est["delete_block"]={"estimable":len(loo),"negative":sum(v<0 for v in loo),"range":[min(loo),max(loo)] if loo else None}
        result["effects"][target]=est
    result["status"]="estimated where supported"
    if all("estimate" in result["effects"][k] for k in ("low","high","difference")):
        assert abs(result["effects"]["low"]["estimate"]-result["effects"]["high"]["estimate"]-result["effects"]["difference"]["estimate"])<1e-10
    return result
def run(source,archive,avonet,previous,out):
    assert digest(archive,"sha256")==ARCHIVE_SHA256[source]
    assert digest(avonet,"md5")==AVONET_MD5
    raw=previous.read_bytes()
    assert hashlib.sha1(f"blob {len(raw)}\0".encode()+raw).hexdigest()==CAPSULE_SHA
    old=json.loads(gzip.decompress(raw))[source]
    t0=pd.read_excel(avonet,sheet_name="AVONET1_BirdLife",usecols=["Species1","Hand-Wing.Index"]).dropna()
    traits=t0.set_index("Species1",verify_integrity=True)["Hand-Wing.Index"].to_dict()
    # Full original equal-area grid, not restricted to bird/plant or rail cells.
    cells={(i,j) for i in range(175) for j in range(75)}
    data=(atlas if source=="ebcc" else french)(archive,cells,traits)
    n=replay(data,old)
    prior_blocks={block(tuple(r["cell"])) for r in old["rows"]}
    results={}
    for name,excluded in (("all",set()),("new_blocks",prior_blocks)):
        rows,years,n_cells=pairs(data,excluded)
        results[name]=dict(eligible_cells=n_cells,years=years,**estimate(rows,years))
    ans={"source":source,"source_sha256":ARCHIVE_SHA256[source],"avonet_md5":AVONET_MD5,
         "method":"Full archive eligible cells; same expected Jaccard from two distinct units and HWI threshold 21 as BBS. All within original 1000km equal-area blocks pairs <=600km; fixed years, endpoint FE and geographic azimuth plus distance-by-azimuth; equal block weight, cluster scores and t interval with informative-block df. Minimum 100 pairs and 8 informative blocks. Old incidence cells replay exactly; new_blocks excludes every block touched by the previous European capsule, not by the global photo panel. No railway exposure in this analysis; historical atlas not a contemporary survey. Independent sources, different unit area/era; not causal dispersal.",
         "old_cell_year_rows_replayed":n,"old_blocks_excluded":len(prior_blocks),"source_audit":data["audit"],"results":results}
    out.parent.mkdir(parents=True,exist_ok=True)
    out.write_text(json.dumps(ans,indent=2,allow_nan=False))
    out.with_name(source+"_full_incidences.json.gz").write_bytes(gzip.compress(json.dumps(data,separators=(",",":"),allow_nan=False).encode(),mtime=0))
    print("EUROPE_DECAY "+json.dumps(ans,allow_nan=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--source",choices=("ebcc","stoc"),required=True)
    for k in ("archive","avonet","previous","out"):p.add_argument("--"+k,type=Path,required=True)
    with threadpool_limits(limits=1):run(**vars(p.parse_args()))
