#!/usr/bin/env python3
"""Spatial support audit joining original butterfly panels to independent rail habitat draws."""
import argparse, collections, hashlib, json, math, statistics, sys
from pathlib import Path
import numpy as np

PANELS=("100km_25","100km_50","200km_25")
CATS=("active_normal","inactive_normal")
METRICS=("all_edge","natural_edge","dependent_edge","built_center","tree_center")
NBOOT=3999
SEED=20261201
FRAMES=[]
def read(p):return json.loads(Path(p).read_text())
def write(p,z):
    p=Path(p);p.parent.mkdir(parents=True,exist_ok=True);p.write_text(json.dumps(z,allow_nan=False))
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def poparg(k):
    i=sys.argv.index(k);p=Path(sys.argv[i+1]);del sys.argv[i:i+2];return p

def frames():
    import analyze_native_context_transfer as old
    out=poparg("--frames-out")
    def capture(rows,road,contrast):
        f,d=old.annual_data(rows,road)
        label=PANELS[len(FRAMES)]
        m={r["key"]:r for r in rows[old.Y[0]]}
        q=[]
        for k,v in sorted(m.items()):
            q.append({"cell":list(k),"continent":v["continent"],"block":v["block"],"active_km":math.expm1(v[old.R.b.ACTIVE]),"inactive_km":math.expm1(v[old.R.b.INACTIVE])})
        n=len(q);nb=len(d[old.Y[0]])
        FRAMES.append((label,q))
        return {"status":"replayed","n_cells":n,"n_blocks":nb}
    old.cv=capture
    old.butterfly()
    m=dict(FRAMES)
    assert tuple(m)==PANELS and [len(m[k]) for k in PANELS]==[686,513,384]
    assert {tuple(r["cell"]) for r in m[PANELS[1]]}<={tuple(r["cell"]) for r in m[PANELS[0]]}
    write(out,{"version":"butterfly-habitat-frames-v1","frames":m})
    print(json.dumps({"native_frames":{k:{"cells":len(v),"both_mapped_status":sum(r["active_km"]>0 and r["inactive_km"]>0 for r in v)} for k,v in m.items()}}),flush=True)

def geometry():
    p=argparse.ArgumentParser()
    for k in ("edge-scripts","helper-scripts","rail-dir","census","status","previous-zip","controls-zip","out"):
        p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    # Reuse the exact two source checkouts used by the original draw workflow.
    sys.path[:0]=[str(a.edge_scripts.resolve()),str(a.helper_scripts.resolve())]
    import analyze_global_unconditional_railkm_habitat as base
    import analyze_global_railkm_context_decomposition as audit
    import analyze_global_railkm_local_background as background
    from scan_fullworld_2025_iNat_plant_macro_grid_v369 import source_coarse_cell
    from pyproj import Transformer
    import zipfile
    previous=audit.load(a.previous_zip);audit.validate(previous)
    if sha(a.controls_zip)!="be956af3c98be9b527c1af3001fbd17d99896c1595b081ad18c3986f775673e6":raise ValueError("Control archive digest")
    with zipfile.ZipFile(a.controls_zip) as z:
        names=[n for n in z.namelist() if n.endswith("global_railkm_local_background.json")]
        if len(names)!=1:raise ValueError("Unexpected control archive")
        ctrl=json.loads(z.read(names[0]))
    assert ctrl["version"]=="global-railkm-local-background-v1" and ctrl["source_sample_sha256"]==audit.SHA and ctrl["original_sample_replayed"]
    cp={(r["status_class"],r["draw"]):r for r in ctrl["rows"]}
    status=read(a.status)
    assert status["source_Overture_release"]==base.SOURCE_RELEASE
    paths=base.validate_files(a.rail_dir,read(a.census))
    lengths,census=base.census(paths,status)
    if census!=previous["length_census"]:raise ValueError("Length census drift")
    draw=base.draw(paths,lengths)
    prev={(r["status_class"],r["draw"]):r for r in previous["rows"]}
    assert len(draw)==len(prev)==1024
    tf=Transformer.from_crs(4326,6933,always_xy=True)
    cells={}
    for r in draw:
        k=r["status_class"],r["draw"];q=prev[k]
        for field in ("block1000","point_state","geometry_status","whole_surface"):
            if r[field]!=q[field]:raise ValueError("Draw replay drift")
        if q.get("measurement") is None:continue
        if r["coords"] is None or k not in cp:raise ValueError("Measured draw missing")
        c=cp[k]
        if c["measurement"]!=q["measurement"] or c["block1000"]!=q["block1000"]:raise ValueError("Control identity drift")
        xy=r["coords"][4]
        key=source_coarse_cell(*xy,tf,100000)
        if key is None:raise ValueError("Measured point outside frozen grid")
        rec=cells.setdefault(tuple(key),{}).setdefault(k[0],{"n":0,"n_controls":0,"sum":{m:0. for m in METRICS},"excess_sum":{m:0. for m in METRICS}})
        val=audit.vals(q)
        rec["n"]+=1
        for m in METRICS:rec["sum"][m]+=val[m]
        if c.get("controls") is not None:
            rec["n_controls"]+=1
            for m in METRICS:rec["excess_sum"][m]+=background.vals(c,m)[2]
    counts={c:sum(m[c]["n"] for m in cells.values() if c in m) for c in CATS}
    controls={c:sum(m[c]["n_controls"] for m in cells.values() if c in m) for c in CATS}
    assert counts==dict(zip(CATS,(479,506))) and controls==dict(zip(CATS,(403,435)))
    out={"version":"railkm-habitat-cell-crosswalk-v1","source_sample_sha":audit.SHA,"source_controls_sha":sha(a.controls_zip),"counts":counts,"controls":controls,
         "cells":[{"cell":list(k),"status":v} for k,v in sorted(cells.items())]}
    write(a.out,out)
    print(json.dumps({"geometry_crosswalk":{"counts":counts,"controls":controls,"unique_cells":len(cells),"both_status_cells":sum(len(v)==2 for v in cells.values())}}),flush=True)

def block_stats(groups,field,count):
    keys=sorted(k for k,v in groups.items() if all(v.get(c,{}).get(count,0)>0 for c in CATS))
    weights=np.array([min(groups[k][c][count] for c in CATS) for k in keys],float)
    out={"n_blocks":len(keys),"overlap_draw_equivalents":int(weights.sum())}
    if len(keys)<20 or weights.sum()<100:return dict(out,status="insufficient_support")
    rng=np.random.default_rng(SEED);ix=rng.integers(0,len(keys),size=(NBOOT,len(keys)))
    wb=weights[ix];out["status"]="estimated";out["effects"]={}
    for m in METRICS:
        d=np.array([groups[k][CATS[0]][field][m]/groups[k][CATS[0]][count]-groups[k][CATS[1]][field][m]/groups[k][CATS[1]][count] for k in keys])
        sims=(wb*d[ix]).sum(axis=1)/wb.sum(axis=1)
        out["effects"][m]={"estimate":float(weights@d/weights.sum()),"interval95_block_bootstrap":np.quantile(sims,[.025,.975]).tolist()}
    return out

def combine():
    p=argparse.ArgumentParser()
    for k in ("frames","geometry","pair-cover","pair-edge","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();f=read(a.frames);g=read(a.geometry);pc=read(a.pair_cover);pe=read(a.pair_edge)
    assert f["version"]=="butterfly-habitat-frames-v1" and g["version"]=="railkm-habitat-cell-crosswalk-v1"
    assert pc["version"]=="railstatus-local-worldcover-2021-v1" and pe["version"]=="paired-rail-single-transect-v2"
    pm={r["draw"]:r for r in pc["pairs"]};em={r["draw"]:r for r in pe["rows"]}
    assert len(pm)==len(em)==126 and set(pm)==set(em)
    for k in pm:assert [v//10 for v in pm[k]["block100"]]==em[k]["block1000"]
    def group(rows,w):
        m={}
        for r in rows:
            k=tuple(r["cell"]) if w==100 else tuple(x//2 for x in r["cell"])
            t=m.setdefault(k,{})
            for c,v in r["status"].items():
                z=t.setdefault(c,{"n":0,"n_controls":0,"sum":{m:0. for m in METRICS},"excess_sum":{m:0. for m in METRICS}})
                for n in ("n","n_controls"):z[n]+=v[n]
                for n in ("sum","excess_sum"):
                    for metric in METRICS:z[n][metric]+=v[n][metric]
        return m
    results={}
    for label,rs in f["frames"].items():
        w=200 if label.startswith("200") else 100
        m=group(g["cells"],w)
        rows={tuple(r["cell"]):r for r in rs}
        bothmap={k for k,r in rows.items() if r["active_km"]>0 and r["inactive_km"]>0}
        tab={k:m[k] for k in rows if k in m}
        def both(k,n,ctrl=False):
            return all(tab.get(k,{}).get(c,{}).get("n_controls" if ctrl else "n",0)>=n for c in CATS)
        def block(k):return (rows[k]["continent"],tuple(rows[k]["block"]) if isinstance(rows[k]["block"],list) else rows[k]["block"])
        out={"cells":len(rows),"blocks":len({block(k) for k in rows}),"cells_with_both_mapped_status":len(bothmap),"cells_with_any_measured_point":len(tab),
             "by_status":{c:{"cells":sum(c in v for v in tab.values()),"points":sum(v[c]["n"] for v in tab.values() if c in v),"control_points":sum(v[c]["n_controls"] for v in tab.values() if c in v)} for c in CATS},
             "same_cell_both_status":{}}
        for n in (1,2,4,8):
            for ctrl in (False,True):
                ks=[k for k in rows if both(k,n,ctrl)]
                out["same_cell_both_status"][str(n)+("_controls" if ctrl else "_rail")]={"cells":len(ks),"blocks":len({block(k) for k in ks})}
        grouped={}
        for k,v in tab.items():
            z=grouped.setdefault(block(k),{})
            for c,q in v.items():
                t=z.setdefault(c,{"n":0,"n_controls":0,"sum":{m:0. for m in METRICS},"excess_sum":{m:0. for m in METRICS}})
                for n in ("n","n_controls"):t[n]+=q[n]
                for n in ("sum","excess_sum"):
                    for mm in METRICS:t[n][mm]+=q[n][mm]
        out["shared_biological_block_rail"]=block_stats(grouped,"sum","n")
        out["shared_biological_block_excess"]=block_stats(grouped,"excess_sum","n_controls")
        pairs=[k for k,r in pm.items() if (tuple(r["block100"]) if w==100 else tuple(v//2 for v in r["block100"])) in rows]
        out["inactive_centered_pair_overlap_upper_bound"]={"original_pairs":len(pairs),"both_worldcover":sum(all(pm[k][c]["status"]=="complete" for c in ("active","inactive")) for k in pairs),
            "both_single_transects":sum(all("rail" in em[k][c] for c in ("active","inactive")) for k in pairs),
            "both_single_transects_and_controls":sum(all(all(z in em[k][c] for z in ("rail","control_left","control_right")) for c in ("active","inactive")) for k in pairs)}
        q=out["same_cell_both_status"]["2_rail"]
        out["primary_direct_link_support"]=q["cells"]>=100 and q["blocks"]>=20
        out["minimum_new_measured_points_for_8_per_status_in_both_mapped_cells"]=sum(max(0,8-tab.get(k,{}).get(c,{}).get("n",0)) for k in bothmap for c in CATS)
        results[label]=out
        print(json.dumps({label:out},allow_nan=False),flush=True)
    write(a.out,{"version":"butterfly-habitat-bridge-support-v1","results":results,
        "limits":"Same-cell exposure coverage audit only; no biological outcome fit. Shared-block effects compare independent physical habitat draws only and do not estimate butterfly use. Paired inactive-centered overlap is an upper bound, not verified active-side cell membership. Map status 2026 vs imagery 2021. No new raster or census; missing points are not absence."})

if __name__=="__main__":
    mode=sys.argv.pop(1)
    {"frames":frames,"geometry":geometry,"combine":combine}[mode]()
