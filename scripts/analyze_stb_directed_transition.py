"""Aligned-pixel transition accounting on the frozen 89/45 STB cohort.
Administrative date is not the last-train date. No active control.
"""
import argparse, collections, hashlib, json, math, sys, zipfile
from pathlib import Path
import numpy as np
from pyproj import Transformer
from rasterio.windows import Window,from_bounds
from shapely.ops import transform,unary_union
from shapely import points,distance
import analyze_stb_equal_window_turnover as turn
import analyze_stb_compositional_recovery as base
import analyze_japan_terminal_glcfcs30d as glc

VALID=glc.VALID
FOREST=glc.FOREST
NEAR,INNER,OUTER,EXCLUDE=glc.NEAR,glc.INNER,glc.OUTER,glc.EXCLUDE
TURN_AGG=turn.aggregate
TURN_SHA="8c84db469196dfafd62adedd6c7a22d63e1b224f6332a9164d04639453eb9d77"
PERIODS=("pre","gap","post","span")
STATES=("F","I","O")

def directional(z,w,ep,previous):
    q=np.where(np.isin(z,list(FOREST)),0,np.where(z==190,1,2))
    den=w.sum()
    def freq(mask):return float(w[mask].sum()/den)
    out={}
    for name,i,j in (("pre",0,1),("gap",1,2),("post",2,3),("span",1,3)):
        a,b=q[i],q[j];scale=5/(ep[j]-ep[i])
        p={(x,y):freq((a==x)&(b==y))*scale for x in range(3) for y in range(3)}
        assert abs(sum(p.values())-scale)<1e-10
        for (x,y),v in p.items():
            out[f"{STATES[x]}_to_{STATES[y]}_{name}"]=v
        loss=p[1,0]+p[1,2]-p[0,1]-p[2,1]
        gain=p[1,0]+p[2,0]-p[0,1]-p[0,2]
        field={"pre":"pre5","post":"post5","gap":"gap_per5","span":"span_per5"}[name]
        if abs(loss+previous["impervious"][field])>1e-10 or abs(gain-previous["forest"][field])>1e-10:
            raise ValueError("Net directional change differs from original")
        out.update({f"impervious_net_loss_{name}":loss,f"forest_net_gain_{name}":gain,
                    f"loss_minus_gain_{name}":loss-gain,
                    f"impervious_gross_loss_{name}":p[1,0]+p[1,2],
                    f"forest_gross_gain_{name}":p[1,0]+p[2,0]})
    # Unscaled observed state sequences, conditional on fixed valid-pixel denominator.
    for x in range(3):
        for y in range(3):
            for v in range(3):
                out[f"path_{STATES[x]}_{STATES[y]}_{STATES[v]}"]=freq((q[1]==x)&(q[2]==y)&(q[3]==v))
    assert abs(sum(v for k,v in out.items() if k.startswith("path_"))-1)<1e-10
    out["baseline_impervious"]=freq(q[1]==1)
    return out

def directed_windows(tiles,ep,lon,lat,lines):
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
        d[label]["directed"] = directional(zz,w,ep,d[label])
        # Same masks and weights as all original compositional estimates.
        # Endpoint pixel transitions, not cumulative annual change.
        pooled=zz.copy()
        pooled[np.isin(pooled,list(FOREST))]=min(FOREST)
        for name,data in (("full",zz),("forest_pooled",pooled)):
            d[label]["pixel_"+name]={"pre":freq(data[0]!=data[1]),
                "post":freq(data[2]!=data[3])}
    return d,"complete"


def aggregate(r,vals):
    out=TURN_AGG(r,vals)
    m=collections.defaultdict(list)
    for v in vals:
        a,b=(v[z]["directed"] for z in ("near","background"))
        for k in a:
            for label,value in (("near",a[k]),("background",b[k]),("delta",a[k]-b[k])):
                m[f"directed_{label}_{k}"].append(value)
        for metric in ("impervious_net_loss","forest_net_gain","loss_minus_gain",
                       "I_to_F","I_to_O","O_to_F","impervious_gross_loss","forest_gross_gain"):
            for period in ("gap","post","span"):
                for label,z in (("near",a),("background",b),("delta",{k:a[k]-b[k] for k in a})):
                    m[f"directed_{label}_{metric}_{period}_minus_pre"].append(z[f"{metric}_{period}"]-z[f"{metric}_pre"])
    out["convergence"].update({k:float(np.mean(x)) for k,x in m.items()})
    return out

def main():
    p=argparse.ArgumentParser()
    for k in ("rail-dir","census","previous","composition","turnover","out"):
        p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    assert hashlib.sha256(a.turnover.read_bytes()).hexdigest()==TURN_SHA
    with zipfile.ZipFile(a.turnover) as z:
        names=[n for n in z.namelist() if n.rsplit("/",1)[-1]=="stb_equal_window_turnover.json"]
        assert len(names)==1
        old=json.loads(z.read(names[0]))
    a.out.parent.mkdir(parents=True,exist_ok=True)
    replay=a.out.with_name("stb_turnover_replay.json")
    turn.pixel_windows=directed_windows
    turn.aggregate=aggregate
    sys.argv=[sys.argv[0],"--rail-dir",str(a.rail_dir),"--census",str(a.census),
              "--previous",str(a.previous),"--composition",str(a.composition),"--out",str(replay)]
    turn.main()
    new=json.loads(replay.read_text())
    count=0
    for kind,metrics in old["effects"].items():
        for k,v in metrics.items():
            assert v==new["effects"][kind][k] or (
                v["status"]==new["effects"][kind][k]["status"]=="estimated" and
                abs(v["estimate"]-new["effects"][kind][k]["estimate"])<1e-10 and
                np.allclose(v["interval95"],new["effects"][kind][k]["interval95"],rtol=0,atol=1e-10))
            count+=1
    effects={};receipts={}
    for kind,rows in base.CAPTURE.items():
        assert len(rows)=={"abandoned":89,"railbanked":45}[kind]
        keys=sorted(k for k in rows[0]["convergence"] if k.startswith("directed_"))
        effects[kind]={k:base.interval(rows,k) for k in keys}
        receipts[kind]=turn.block_receipts(rows,keys)
    out={"version":"stb-directed-transition-v1","replayed_turnover_entries":count,
         "support":{k:{"dockets":len(v),"blocks":len(receipts[k])} for k,v in base.CAPTURE.items()},
         "primary":"abandoned/directed_delta_loss_minus_gain_gap_minus_pre",
         "secondary":"abandoned/directed_delta_loss_minus_gain_post_minus_pre",
         "units":"fraction per 5 years for rates; unscaled fraction for paths and baseline",
         "effects":effects,"anonymous_block_means":receipts,
         "limits":["posthoc diagnostic on original cohort","administrative event, not last train",
                   "gap and span duration varies; annualization does not resolve timing",
                   "path states at observed epochs, not exact transition dates","O is all nonforest nonimpervious valid classes, not necessarily natural vegetation",
                   "no causal claim, no active control or matched pathway comparison"]}
    a.out.write_text(json.dumps(out,indent=2,allow_nan=False))
    select={kind:{k:v for k,v in rr.items() if k.startswith("directed_delta_") and
            any(m in k for m in ("net_loss","net_gain","loss_minus_gain","I_to_F","I_to_O","O_to_F","path_I_"))}
            for kind,rr in effects.items()}
    print("DIRECTED_RESULT "+json.dumps({"support":out["support"],"replayed":count,"effects":select},allow_nan=False),flush=True)
if __name__=="__main__":main()
