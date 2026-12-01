#!/usr/bin/env python3
"""Equal-five-year matched local turnover diagnostic, with aligned-pixel transitions.

Exact original GLC_FCS30D window reader with added per-pixel endpoint changes.
No new sites, years, spatial masks or land-cover eligibility.
"""
import argparse, collections, hashlib, json, math, sys, zipfile
from pathlib import Path
import numpy as np
from pyproj import Transformer
from rasterio.windows import Window,from_bounds
from shapely.ops import transform,unary_union
from shapely import points,distance
import analyze_stb_compositional_recovery as base
import analyze_japan_terminal_glcfcs30d as glc

VALID=glc.VALID
FOREST=glc.FOREST
NEAR,INNER,OUTER,EXCLUDE=glc.NEAR,glc.INNER,glc.OUTER,glc.EXCLUDE
PREVIOUS_SHA="4380b088f308c20505d8491848c873431318f5bbbe40d301d920579aeeaa0451"
ORIG_AGG=base.extended_aggregate

def pixel_windows(tiles,ep,lon,lat,lines):
    tf=Transformer.from_crs(4326,f"+proj=aeqd +lat_0={lat} +lon_0={lon} +datum=WGS84 +units=m +no_defs",always_xy=True)
    dy=.006;dx=dy/math.cos(math.radians(abs(lat)+dy))
    bounds=(lon-dx,lat-dy,lon+dx,lat+dy)
    rail=unary_union([transform(tf.transform,g) for _,g in lines])
    if rail.is_empty:raise ValueError("missing historical line")
    data=[];ww=[];nn=[];bb=[];aa=[]
    for w in range(math.floor(bounds[0]/5)*5,math.floor(bounds[2]/5)*5+1,5):
        for n in range((math.floor(bounds[1]/5)+1)*5,(math.floor(bounds[3]/5)+1)*5+1,5):
            # Nominal 5-degree tile mask avoids duplicate edge pixels.
            left=max(bounds[0],w);right=min(bounds[2],w+5)
            bottom=max(bounds[1],n-5);top=min(bounds[3],n)
            if not left<right or not bottom<top:continue
            ds=tiles.open(ep[0],w,n)
            raw=from_bounds(left,bottom,right,top,ds.transform)
            i=max(0,math.floor(raw.col_off));k=max(0,math.floor(raw.row_off))
            i1=min(ds.width,math.ceil(raw.col_off+raw.width));k1=min(ds.height,math.ceil(raw.row_off+raw.height))
            win=Window(i,k,i1-i,k1-k)
            tr=ds.window_transform(win)
            v=[]
            for yr in ep:
                dd=tiles.open(yr,w,n)
                if dd.transform!=ds.transform or dd.shape!=ds.shape:
                    raise ValueError("temporal pixel alignment changed")
                v.append(dd.read(1,window=win))
            iy,ix=np.indices(v[0].shape)
            lo=tr.c+(ix+.5)*tr.a;la=tr.f+(iy+.5)*tr.e
            tile=(lo>=w)&(lo<w+5)&(la>n-5)&(la<=n)
            x,y=tf.transform(lo,la)
            rad=np.hypot(x,y)
            near=tile&(rad<=NEAR)
            ann=tile&(rad>=INNER)&(rad<=OUTER)
            bg=ann.copy()
            if ann.any():bg[ann]=distance(points(x[ann],y[ann]),rail)>=EXCLUDE
            data.append(np.stack(v).reshape(4,-1))
            ww.append(np.cos(np.radians(la)).ravel())
            nn.append(near.ravel());bb.append(bg.ravel());aa.append(ann.ravel())
    if not data:return None,"no_pixels"
    z=np.concatenate(data,axis=1);weight=np.concatenate(ww)
    near,bg,ann=map(np.concatenate,(nn,bb,aa))
    if near.sum()<30 or ann.sum()<100:return None,"insufficient_pixel_geometry"
    if weight[bg].sum()<.5*weight[ann].sum():return None,"insufficient_background"
    valid=np.all(np.isin(z,list(VALID)),axis=0)
    d={}
    for label,mask in (("near",near),("background",bg)):
        if weight[valid&mask].sum()<.95*weight[mask].sum():return None,"invalid_temporal_pixels"
        zz=z[:,valid&mask];w=weight[valid&mask];den=w.sum()
        d[label]={}
        for name,codes in glc.OUTCOMES.items():
            b=np.isin(zz,list(codes))
            def freq(a):return float(w[a].sum()/den)
            pre=freq(b[1])-freq(b[0])
            post=freq(b[3])-freq(b[2])
            span=(freq(b[3])-freq(b[1]))*5/(ep[3]-ep[1])
            gap=(freq(b[2])-freq(b[1]))*5/(ep[2]-ep[1])
            d[label][name]={"pre5":pre,"post5":post,"span_per5":span,
                "span_minus_pre":span-pre,"post_minus_pre":post-pre,"gap_per5":gap,
                "span_gross_gain_per5":freq(~b[1]&b[3])*5/(ep[3]-ep[1]),
                "span_gross_loss_per5":freq(b[1]&~b[3])*5/(ep[3]-ep[1]),
                "pre1_cover":freq(b[1])}
        # Same masks and weights as all original compositional estimates.
        # Endpoint pixel transitions, not cumulative annual change.
        pooled=zz.copy()
        pooled[np.isin(pooled,list(FOREST))]=min(FOREST)
        for name,data in (("full",zz),("forest_pooled",pooled)):
            d[label]["pixel_"+name]={"pre":freq(data[0]!=data[1]),
                "post":freq(data[2]!=data[3])}
    return d,"complete"


def measure(n,b,pre_gross,post_gross):
    # At a fixed spatial mask the total variation of class fractions is
    # bounded by the fraction of pixels changing class between endpoints.
    pre_net=base.tv(n[0],n[1]);post_net=base.tv(n[2],n[3])
    if pre_net>pre_gross+1e-10 or post_net>post_gross+1e-10:
        raise ValueError("Net change exceeds gross pixel change")
    return {"net_pre":pre_net,"net_post":post_net,
            "gross_pre":pre_gross,"gross_post":post_gross,
            "balanced_pre":pre_gross-pre_net,"balanced_post":post_gross-post_net}

def site_turnover(v,ep):
    n,b=base.vectors(v,ep)
    out={}
    for label,a,c in (("full",n,b),("forest_pooled",base.coarse(n),base.coarse(b))):
        zones={}
        for z,x in (("near",a),("background",c)):
            p=v[z]["pixel_"+label]
            zones[z]=measure(x,None,p["pre"],p["post"])
        for metric in ("net","gross","balanced"):
            near=zones["near"][metric+"_post"]-zones["near"][metric+"_pre"]
            bg=zones["background"][metric+"_post"]-zones["background"][metric+"_pre"]
            for zone,d in zones.items():
                for period in ("pre","post"):
                    out[f"{label}_{metric}_{zone}_{period}"]=d[metric+"_"+period]
            out[f"{label}_{metric}_near_change"]=near
            out[f"{label}_{metric}_background_change"]=bg
            out[f"{label}_{metric}_paired_change"]=near-bg
        for suffix in ("near_change","background_change","paired_change"):
            assert abs(out[f"{label}_gross_{suffix}"]-out[f"{label}_net_{suffix}"]-out[f"{label}_balanced_{suffix}"])<1e-12
    return out

def aggregate(r,vals):
    out=ORIG_AGG(r,vals)
    m=collections.defaultdict(list)
    for v in vals:
        for k,x in site_turnover(v,r["epoch"]).items():m["turnover_"+k].append(x)
    out["convergence"].update({k:float(np.mean(v)) for k,v in m.items()})
    return out

def read_zip(p):
    if hashlib.sha256(p.read_bytes()).hexdigest()!=PREVIOUS_SHA:raise ValueError("Prior convergence ZIP digest mismatch")
    with zipfile.ZipFile(p) as z:
        names=[n for n in z.namelist() if n.rsplit("/",1)[-1]=="stb_composition_recovery.json"]
        if len(names)!=1:raise ValueError("Unexpected prior convergence archive")
        old=json.loads(z.read(names[0]))
    if old["version"]!="stb-local-composition-convergence-v1" or not old["original_replay"]:raise ValueError("Wrong prior convergence version")
    return old

def replay(old,new):
    count=0
    for kind,groups in old["effects"].items():
        for group,metrics in groups.items():
            for k,x in metrics.items():
                y=new["effects"][kind][group][k]
                if any(x[f]!=y[f] for f in ("status","n_groups","n_blocks")):raise ValueError("Prior support mismatch")
                if x["status"]=="estimated":
                    if x["block_signs"]!=y["block_signs"] or max(abs(x["estimate"]-y["estimate"]),*(abs(i-j) for i,j in zip(x["interval95"],y["interval95"])))>1e-10:raise ValueError("Prior convergence result mismatch")
                count+=1
    return count

def block_receipts(rows,keys):
    groups=collections.defaultdict(list)
    for r in rows:groups[tuple(r["block"])].append(r["convergence"])
    # Anonymous block summaries only; no docket or location identifiers.
    return [{"n_dockets":len(v),"values":{k:float(np.mean([r[k] for r in v])) for k in keys}} for _,v in sorted(groups.items())]

def selftest():
    base.selftest()
    n=np.array([[.5,.5],[.5,.5],[.5,.5],[.7,.3]])
    x=measure(n,None,.8,.2)
    assert abs(x["net_post"]-.2)<1e-12 and abs(x["balanced_pre"]-.8)<1e-12
    # Identical fractions can coexist with completely exchanged pixels.
    try:measure(n,None,.8,.1)
    except ValueError:pass
    else:raise AssertionError("Net/gross identity not checked")
    print("equal-window pixel transition tests passed",flush=True)

def main():
    p=argparse.ArgumentParser()
    for k in ("rail-dir","census","previous","composition","out"):p.add_argument("--"+k,type=Path)
    p.add_argument("--self-test",action="store_true")
    a=p.parse_args();selftest()
    if a.self_test:return
    old=read_zip(a.composition)
    a.out.parent.mkdir(parents=True,exist_ok=True)
    intermediate=a.out.with_name("stb_composition_replay.json")
    base.WINDOWS=pixel_windows;base.extended_aggregate=aggregate
    sys.argv=[sys.argv[0],"--rail-dir",str(a.rail_dir),"--census",str(a.census),"--previous",str(a.previous),"--out",str(intermediate)]
    base.main()
    replayed=json.loads(intermediate.read_text())
    n=replay(old,replayed)
    effects={};receipts={}
    for kind,rows in base.CAPTURE.items():
        keys=sorted(k for k in rows[0]["convergence"] if k.startswith("turnover_"))
        effects[kind]={k:base.interval(rows,k) for k in keys}
        receipts[kind]=block_receipts(rows,keys)
        for label in ("full","forest_pooled"):
            for period in ("pre","post"):
                for zone in ("near","background"):
                    oldk=label+"_"+zone+"_turnover_"+period
                    newk="turnover_"+label+"_net_"+zone+"_"+period
                    # Reproduce old equal-window net estimates under new names.
                    assert abs(effects[kind][newk]["estimate"]-old["effects"][kind]["all"][oldk]["estimate"])<1e-10
    out={"version":"stb-equal-window-turnover-v1","prior_composition_sha256":PREVIOUS_SHA,
         "replayed_convergence_entries":n,"original_forest_impervious_replayed":True,
         "primary":"abandoned/turnover_full_net_paired_change","secondary":"abandoned/turnover_full_gross_paired_change",
         "effects":effects,"anonymous_block_means":receipts,
         "limits":["Retrospective endpoint diagnostic on the same US administrative cohort; no independent replication",
                   "Equal five-year windows, paired local near-background change; no continuously active railway control",
                   "Gross means fraction of aligned valid pixels with different endpoint classes, not cumulative transitions or disturbance rates",
                   "Thirty-metre class changes can include mapping error; actual cessation date unknown",
                   "Negative turnover change is not directional recovery or vegetation stability proof"]}
    a.out.write_text(json.dumps(out,allow_nan=False,indent=2))
    print(json.dumps({k:v for k,v in out.items() if k!="anonymous_block_means"},allow_nan=False),flush=True)
if __name__=="__main__":main()
