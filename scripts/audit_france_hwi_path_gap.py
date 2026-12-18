"""Frozen France-only symmetric woody path-gap audit, 2026-12-13.

Run from repository root: python scripts/audit_france_hwi_path_gap.py --out results/france_hwi_path
Input is the previously published matched-set archive, not a new occurrence sample.
No coordinates, individual IDs or raw raster pixels are exported.
"""
import argparse
import hashlib
import json
import math
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.stats import t
from pyproj import Transformer

ROOT = Path("docs/railway_edges")
BLOB = "a68f03c6a10848e300c83047fe6e550b1fa13877"
VALID = (1, 2, 4, 5, 7, 8, 9, 11)
WOOD = 2
TRIM = 50.0
STEP = 10.0
OFFSETS = (-10.0, 0.0, 10.0)
MIN_CELLS = 10
MIN_COVERAGE = .90
PRED = ("x", "endpoint_tv", "tree_difference", "length_difference", "mean_tree", "mean_length")
FWD = Transformer.from_crs(4326, 2154, always_xy=True)
INV = Transformer.from_crs(2154, 4326, always_xy=True)


def load(name):
    return json.loads((ROOT / name).read_bytes())


def groups(rows, key):
    g = defaultdict(list)
    for r in rows:
        g[key(r)].append(r)
    return g


def tv(v):
    return float(np.abs(np.asarray(v[0])-v[1]).sum()/2)


def normalized_gap(pixel):
    pixel = np.asarray(pixel)
    if pixel.ndim != 2 or pixel.shape[1] != len(OFFSETS) or not len(pixel):
        raise ValueError("invalid transect matrix")
    if not np.isin(pixel, VALID).all():
        return None
    longest = run = 0
    for nonwood in np.all(pixel != WOOD, axis=1):
        run = run + 1 if nonwood else 0
        longest = max(longest, run)
    return longest / len(pixel)


def path_points(geom, year):
    xy = np.asarray([FWD.transform(*p) for p in geom["xy"]])
    assert xy.shape == (2, 2)
    # Canonical orientation: the gap metric is invariant to traversal direction.
    if tuple(xy[0]) > tuple(xy[1]):
        xy = xy[::-1]
    vec = xy[1] - xy[0]
    length = float(np.linalg.norm(vec))
    if abs(length - geom["distance_m"]) > max(5., .01 * length):
        raise ValueError("archived and projected distances disagree")
    if length <= 2 * TRIM:
        raise ValueError("path too short under frozen trim")
    unit = vec / length
    normal = np.array([-unit[1], unit[0]])
    n = int(math.ceil((length-2*TRIM)/STEP))
    centers = TRIM + (np.arange(n)+.5)*(length-2*TRIM)/n
    pts = xy[0] + centers[:,None,None]*unit[None,None,:] + np.array(OFFSETS)[None,:,None]*normal[None,None,:]
    lon, lat = INV.transform(pts[:,:,0].ravel(), pts[:,:,1].ravel())
    return [[(int(year), round(float(lon[i+j]),7), round(float(lat[i+j]),7))
             for j in range(len(OFFSETS))] for i in range(0,len(lon),len(OFFSETS))]


def read_archive():
    raw = (ROOT / "hwi_edge_distance_band_observations.json").read_bytes()
    digest = hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()
    if digest != BLOB:
        raise ValueError("unexpected matched-set archive")
    p = json.loads(raw)
    out = []
    for season in ("early","late"):
        a = p["fr_"+season]["crossing_angle_60"]["arms"]["active"]
        for rule,b in (("endpoint",a),("single_band",a["all_points_single_band"])):
            valid = [r for r in b["observations"] if r["diff"] is not None]
            assert len(valid) == b["summary"]["estimable"]
            def replay(v,k):
                cell_means=[]
                for rr in groups(v,lambda r:tuple(r["cell"])).values():
                    cell_means.append(np.mean([np.mean([r[k] for r in yy]) for yy in groups(rr,lambda r:r["year"]).values()]))
                return np.mean(cell_means)
            for k in ("low","high","diff"):
                assert abs(replay(valid,k)-b["summary"][k]) < 1e-10
            for r in valid:
                a,c = r["geometry"]["along"],r["geometry"]["across"]
                for i,k in enumerate(("low","high")):
                    aa,cc = r["counts"]["along"][i],r["counts"]["across"][i]
                    assert aa[1]>0 and cc[1]>0
                    assert abs(r[k]-(aa[0]/aa[1]-cc[0]/cc[1])) < 1e-10
                assert abs(r["diff"]-r["low"]+r["high"])<1e-10
                ta,tc = np.mean(np.asarray(a["cover"])[:,0]),np.mean(np.asarray(c["cover"])[:,0])
                out.append(dict(
                    id=hashlib.sha256(json.dumps([season,r["year"],sorted(r["events"]["along"]),sorted(r["events"]["across"])],sort_keys=True).encode()).hexdigest()[:20],
                    season=season,rule=rule,cell=",".join(map(str,r["cell"])),year=r["year"],D=r["diff"],low=r["low"],high=r["high"],
                    local=(r["n_locations"]==3 and r["same_feature"] is True and r["same_team"] is True),
                    endpoint_tv=tv(c["cover"])-tv(a["cover"]),tree_difference=float(ta-tc),
                    length_difference=(a["distance_m"]-c["distance_m"])/1000,
                    mean_tree=float((ta+tc)/2),mean_length=(a["distance_m"]+c["distance_m"])/2000,
                    along=path_points(a,r["year"]),across=path_points(c,r["year"])))
    assert sum(r["rule"]=="endpoint" for r in out)==82
    assert sum(r["rule"]=="single_band" for r in out)==32
    return out


def tile_key(q):
    y, lon, lat = q
    return f"{int((lon+180)//6)+1:02d}{'CDEFGHJKLMNPQRSTUVWX'[int((lat+80)//8)]}_{y}"


def sample(rows, cache):
    from forest_edge_tiles import SparseTile
    pinned={}
    for source,key in (("france_trackside_tree_gap_results.json","tiles"),("france_crosswidth_return.json","tiles"),("hwi_directional_sites.json","annual_cover_etag")):
        for tile,tag in load(source)[key].items():
            if tile in pinned and pinned[tile]!=tag:
                raise ValueError("inconsistent archived tile identity: "+tile)
            pinned[tile]=tag
    points={q for r in rows for k in ("along","across") for cut in r[k] for q in cut}
    tiles=groups(sorted(points),tile_key)
    print(f"{len(points)} requested points, {len(tiles)} native tiles",flush=True)
    result, tags = {}, {}
    for tile, keys in sorted(tiles.items()):
        if tile not in pinned:
            raise ValueError("tile not present in archived source ETag ledger: "+tile)
        with SparseTile(tile,cache,memory_only=True) as ds:
            if ds.etag!=pinned[tile]:
                raise ValueError("annual source ETag differs: "+tile)
            tr=Transformer.from_crs(4326,ds.crs,always_xy=True)
            xx,yy=tr.transform(*np.array([q[1:] for q in keys]).T)
            vals=ds.sample_pixels(xx,yy)
            result.update(zip(keys,map(int,vals)))
            tags[tile]=ds.etag
        print(f"{tile}: {len(keys)} samples, verified ETag",flush=True)
    assert len(result)==len(points)
    return result,tags


def centered(rows, year=False):
    """Equal-cell, then equal-stratum, then equal-row weights after centering."""
    blocks=defaultdict(list)
    for (cell,season,*_),rr in groups(rows,lambda r:(r["cell"],r["season"],r["year"]) if year else (r["cell"],r["season"])).items():
        z=np.array([[r[k] for k in (*PRED,"D","low","high")] for r in rr],dtype=float)
        z=z-z.mean(axis=0)
        blocks[cell].append(z)
    return {c:np.concatenate([z/np.sqrt(len(z)*len(zz)) for z in zz]) for c,zz in blocks.items()
            if any(np.max(np.abs(z[:,:len(PRED)]))>1e-12 for z in zz)}


def solve(z, outcome=0):
    p=len(PRED); x=z[:,:p]; y=z[:,p+outcome]
    nuisance=x[:,1:]
    xr=x[:,0]-nuisance@np.linalg.lstsq(nuisance,x[:,0],rcond=1e-10)[0]
    if float(xr@xr)<1e-10 or np.linalg.matrix_rank(x,tol=1e-10) < p:
        return None
    if len(z) <= p:
        return None
    beta=np.linalg.lstsq(x,y,rcond=1e-10)[0]
    return beta


def assess(rows, expected, year=False, local=False):
    valid=[r for r in rows if r["x"] is not None]
    cells=centered(valid,year=year)
    informative=[c for c,z in cells.items() if np.sum(z[:,0]**2)>1e-12]
    sign_cells={k:len({r["cell"] for r in valid if test(r["x"])})
                for k,test in (("positive",lambda x:x>1e-10),("negative",lambda x:x< -1e-10))}
    info=dict(sets_total=expected,sets_valid=len(valid),cells=len(set(r["cell"] for r in valid)),
              model_cells=len(cells),informative_cells=len(informative),x_sign_cells=sign_cells,
              x_range=[float(min(r["x"] for r in valid)),float(max(r["x"] for r in valid))] if valid else None)
    # Same gate on all comparisons; no threshold relaxation. Additional sensitivity support may be smaller.
    gate=len(valid)>=MIN_COVERAGE*expected and len(informative)>=MIN_CELLS and min(sign_cells.values())>=3
    info["support_gate"]=bool(gate)
    if not gate:
        info["status"]="insufficient_support_no_fit"
        return info
    z=np.concatenate(list(cells.values()))
    allfits=[]
    for k in range(3):
        b=solve(z,k)
        if b is None:
            info["status"]="rank_failure_no_fit"
            return info
        loo=[]
        held=[]
        for c,test in cells.items():
            train=np.concatenate([v for cc,v in cells.items() if cc!=c])
            v=solve(train,k)
            if v is None:
                info["status"]="delete_cell_rank_failure_no_fit"
                return info
            loo.append(.1*float(v[0]))
            p=len(PRED)
            baseline=np.linalg.lstsq(train[:,1:p],train[:,p+k],rcond=1e-10)[0]
            e0=float(np.sum((test[:,p+k]-test[:,1:p]@baseline)**2))
            e1=float(np.sum((test[:,p+k]-test[:,:p]@v)**2))
            held.append((e0,e1))
        loo=np.array(loo); n=len(loo)
        coef=.1*float(b[0])
        se=float(np.sqrt((n-1)/n*np.sum((loo-loo.mean())**2)))
        h=float(t.ppf(.975,n-1)*se)
        e0,e1=np.mean(held,axis=0)
        allfits.append(dict(beta_per_0p1=coef,ci95=[coef-h,coef+h],loo_range=[float(loo.min()),float(loo.max())],
                            held_cell_centered_mse_base=float(e0),held_cell_centered_mse_full=float(e1),
                            held_cell_centered_mse_gain=float((e0-e1)/e0) if e0>0 else None))
    info.update(status="estimated",fits=dict(zip(("D","low","high"),allfits)))
    primary=allfits[0]
    info["directional_hypothesis_supported"]=bool(primary["ci95"][0]>0 and primary["held_cell_centered_mse_gain"] is not None and primary["held_cell_centered_mse_gain"]>0)
    return info


def self_test():
    assert normalized_gap([[2,1,1],[1,1,1],[1,1,1],[2,1,1]])==.5
    assert normalized_gap([[1,1,1]]*5)==1.
    assert normalized_gap([[2,1,1]]*5)==0.
    assert normalized_gap([[0,1,1]]) is None
    assert normalized_gap([[1,1,1],[2,1,1],[1,1,1]])==normalized_gap([[1,1,1],[2,1,1],[1,1,1]][::-1])
    rng=np.random.default_rng(37)
    rows=[]
    for cell in range(12):
        for k in range(8):
            v=rng.uniform(-.5,.5,size=len(PRED))
            r=dict(zip(PRED,v))
            r.update(cell=str(cell),season="early",year=2020,D=.7*v[0]+.2*v[1],low=.9*v[0]+.2*v[1],high=.2*v[0])
            rows.append(r)
    out=assess(rows,len(rows))
    assert out["status"]=="estimated"
    assert abs(out["fits"]["D"]["beta_per_0p1"]-.07)<1e-9
    assert out["directional_hypothesis_supported"]
    assert assess(rows[:16],16)["status"]=="insufficient_support_no_fit"
    print("synthetic gap, missing-data, regression and support tests passed",flush=True)


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--out",type=Path,default=Path("results/france_hwi_path"))
    ap.add_argument("--cache",type=Path,default=Path("work/france_hwi_path"))
    ap.add_argument("--self-test",action="store_true")
    args=ap.parse_args()
    self_test()
    rows=read_archive()
    if args.self_test:
        print("82 endpoint / 32 nested strict sets; original four summaries and Jaccard counts replayed",flush=True)
        return
    args.out.mkdir(parents=True,exist_ok=True)
    pixels,tags=sample(rows,args.cache)
    for r in rows:
        for k in ("along","across"):
            cuts=r.pop(k)
            r[k+"_gap"]=normalized_gap([[pixels[q] for q in cut] for cut in cuts])
            r[k+"_transects"]=len(cuts)
        r["x"]=(r["across_gap"]-r["along_gap"]) if r["along_gap"] is not None and r["across_gap"] is not None else None
    ep=[r for r in rows if r["rule"]=="endpoint"]
    st=[r for r in rows if r["rule"]=="single_band"]
    loc=[r for r in ep if r["local"]]
    specs={"primary":assess(ep,82),"strict_single_band":assess(st,32),
           "same_anchor_team_feature":assess(loc,len(loc)),"cell_season_year":assess(ep,82,year=True)}
    for s in ("early","late"):
        v=[r for r in ep if r["season"]==s]
        specs[s]=assess(v,len(v))
    result=dict(input_git_blob=BLOB,tiles=tags,metric="across minus along normalized longest nonwood gap",
                trim_m=TRIM,step_max_m=STEP,offsets_m=OFFSETS,valid_classes=VALID,wood_class=WOOD,
                minimum_informative_cells=MIN_CELLS,minimum_valid_fraction=MIN_COVERAGE,
                models=specs,scope="archived French matched sets, exploratory symmetric path proxy, not bird trajectories or causal rail effect")
    (args.out/"summary.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    (args.out/"pair_metrics.json").write_text(json.dumps(rows,indent=2,allow_nan=False)+"\n")
    print(json.dumps(result,indent=2,allow_nan=False),flush=True)


if __name__=="__main__":
    main()
