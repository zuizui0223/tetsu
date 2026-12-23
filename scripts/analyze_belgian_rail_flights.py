"""Compare tracked gull movements with real and locally displaced railway axes."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import shutil
from urllib.request import urlopen

import numpy as np
import pandas as pd
from pyproj import Transformer
import shapely as sh
from shapely.geometry import LineString, Point, shape
from shapely.ops import transform

DOCS = Path(__file__).resolve().parents[1]/"docs"/"railway_edges"
CRS = Transformer.from_crs(4326,32631,always_xy=True)
INV = Transformer.from_crs(32631,4326,always_xy=True)
SPECIES = ("HG_OOSTENDE","LBBG_ZEEBRUGGE")
RECORDS = dict(zip(SPECIES, (10054230, 12336021)))
YEARS = (2019,2020,2021)


def parts(g,minlen=100):
    if g.is_empty:
        return []
    if g.geom_type == "LineString":
        return [g] if g.length>=minlen else []
    return [line for item in getattr(g,"geoms",[]) for line in parts(item,minlen)]


def axes(work, rebuild=False):
    frozen=DOCS/"tracked_gull_axes.json.gz"
    if not rebuild:
        snapshot=json.loads(gzip.decompress(frozen.read_bytes()))
        return {k:[sh.from_wkb(bytes.fromhex(h)) for h in v] for k,v in snapshot["axes_wkb"].items()},snapshot["osm_date"]
    station = Point(*CRS.transform(2.9259,51.2287))
    ring = station.buffer(17000).difference(station.buffer(3000))
    osm = json.loads((work/"waytest4.json").read_bytes())
    old = [LineString([(n["lon"],n["lat"]) for n in w["geometry"]]) for w in osm["elements"]
           if w["tags"].get("name")=="Groene 62" and w["tags"].get("highway") in ("cycleway","path")]
    source = json.loads((work/"infrabel.geojson").read_bytes())["features"]
    local=[]; active=[]
    for f in source:
        if not f["geometry"]:
            continue
        q=shape(f["geometry"])
        if not q.intersects(sh.box(2.58,50.97,3.29,51.45)):
            continue
        q=transform(CRS.transform,q)
        local.append(q)
        if f["properties"]["label"]=="50A":
            active.append(q)
    old=[transform(CRS.transform,l) for l in old]
    exclusion=sh.union_all(local+old).buffer(250)
    result={}
    for name,lines in (("active",active),("former",old)):
        merged=sh.line_merge(sh.union_all([l.intersection(ring) for l in lines]))
        geo=[l if station.distance(Point(l.coords[0]))<station.distance(Point(l.coords[-1]))
             else sh.reverse(l) for l in parts(merged)]
        result[name+"_rail"]=geo
        for side,dist in (("left",500),("right",-500)):
            result[name+"_"+side]=[c for l in geo for part in parts(l.offset_curve(dist))
                                   for c in parts(part.difference(exclusion))]
    return result,osm["osm3s"]["timestamp_osm_base"]


def steps(path):
    cols=["timestamp","individual-local-identifier","tag-local-identifier","location-long","location-lat",
          "visible","location-error-numerical","import-marked-outlier","manually-marked-outlier","sensor-type"]
    return steps_from_fixes(pd.read_csv(path,usecols=cols,low_memory=False))


def steps_from_fixes(df, use_hdop=False):
    n=len(df)
    df.columns=[c.replace("-","_") for c in df.columns]
    df["bird"]=df["individual_local_identifier"].astype("string")
    df["time"]=pd.to_datetime(df.timestamp,format="mixed",utc=True)
    df=df.dropna(subset=["bird","time"]).sort_values(["bird","time"])
    df=df.drop_duplicates(["bird","time","location_long","location_lat"])
    if use_hdop:
        position_ok = df["gps:hdop"].gt(0) & df["gps:hdop"].le(5) & df["gps:satellite_count"].ge(4)
    else:
        position_ok = df.location_error_numerical.between(0,25)
    manual = df.get("manually_marked_outlier", pd.Series(False, index=df.index))
    quality=(df.visible.eq(True) & ~df.import_marked_outlier.eq(True) & ~manual.eq(True)
             & df.sensor_type.eq("gps") & position_ok
             & ~df.duplicated(["bird","time"],keep=False))
    # Shift before imposing the local bounds or location quality filters.
    following=df.shift(-1)
    dt=(following.time-df.time).dt.total_seconds()
    local=df.location_long.between(2.55,3.32) & df.location_lat.between(50.96,51.46)
    valid=(quality & quality.shift(-1,fill_value=False) & local & dt.between(5,300)
           & df.bird.eq(following.bird) & df.tag_local_identifier.eq(following.tag_local_identifier))
    a=df.loc[valid]; e=following.loc[valid]
    x,y=CRS.transform(a.location_long.to_numpy(),a.location_lat.to_numpy())
    u,v=CRS.transform(e.location_long.to_numpy(),e.location_lat.to_numpy())
    length=np.hypot(u-x,v-y); speed=length/dt[valid].to_numpy()
    keep=(length>=50)&(length<=1000)&(speed>=3)&(speed<=35)
    times=a.time.dt.tz_convert(None)
    out=pd.DataFrame(dict(bird=a.bird.to_numpy(),time=times.to_numpy(),quarter=times.dt.to_period("Q").astype(str).to_numpy(),
                          tag=a.tag_local_identifier.to_numpy(),end_time=e.time.dt.tz_convert(None).to_numpy(),
                          x=x,y=y,u=u,v=v,length=length))
    return out.loc[keep].reset_index(drop=True),n


def bouts(s,geo):
    points=sh.points(s.x,s.y); lines=np.array(geo,dtype=object)
    idx,dist=sh.STRtree(lines).query_nearest(points,max_distance=250,return_distance=True,all_matches=False)
    keep=dist>=25
    ix=idx[0,keep]; selected=lines[idx[1,keep]]; p=points[ix]
    z=s.iloc[ix].reset_index(drop=True)
    end=sh.points(z.u,z.v)
    pos=sh.line_locate_point(selected,p)
    length=sh.length(selected)
    keep=(pos>=25)&(pos<=length-25)
    z=z.loc[keep].copy(); selected=selected[keep]; pos=pos[keep]; end=end[keep]
    tangent0=sh.line_interpolate_point(selected,pos-10)
    tangent1=sh.line_interpolate_point(selected,pos+10)
    dx=sh.get_x(tangent1)-sh.get_x(tangent0); dy=sh.get_y(tangent1)-sh.get_y(tangent0)
    mid=sh.line_interpolate_point(selected,pos)
    u=(z.u-z.x).to_numpy(); v=(z.v-z.y).to_numpy()
    cosine=(dx*u+dy*v)/(np.hypot(dx,dy)*z.length.to_numpy())
    z["alignment"]=2*cosine**2-1
    flight=sh.linestrings(np.stack([z[["x","y"]].to_numpy(),z[["u","v"]].to_numpy()],axis=1))
    finish=sh.line_locate_point(selected,end)
    t0=sh.line_interpolate_point(selected,np.clip(finish-10,0,None))
    t1=sh.line_interpolate_point(selected,np.minimum(sh.length(selected),finish+10))
    endmid=sh.line_interpolate_point(selected,finish)
    startsign=dx*(z.y.to_numpy()-sh.get_y(mid))-dy*(z.x.to_numpy()-sh.get_x(mid))
    endsign=(sh.get_x(t1)-sh.get_x(t0))*(z.v.to_numpy()-sh.get_y(endmid))-(sh.get_y(t1)-sh.get_y(t0))*(z.u.to_numpy()-sh.get_x(endmid))
    cvalid=sh.distance(end,selected)>=25
    z["crossing"]=np.where(cvalid,sh.crosses(flight,selected)&(startsign*endsign<0),np.nan)
    z=z.sort_values(["bird","time"])
    new=(z.bird.ne(z.bird.shift()) | z.quarter.ne(z.quarter.shift()) |
         (z.time.diff().dt.total_seconds()>600))
    z["bout"]=new.cumsum()
    return z.groupby(["bird","quarter","bout"],as_index=False).agg(
            alignment=("alignment","mean"),crossing=("crossing","max"),steps=("time","size"))


def matched(pivot, contrast, required):
    complete=pivot.dropna(subset=required)
    by_bird=contrast(complete).groupby(level="bird").mean()
    ans={"bird_quarters":len(complete),"birds":len(by_bird),"estimate":None,
         "individual_bootstrap95":None,"positive_birds":int((by_bird>0).sum())}
    if len(by_bird):
        ans["estimate"]=float(by_bird.mean())
    if len(by_bird)>=5:
        rng=np.random.default_rng(20261202)
        series=rng.choice(by_bird.to_numpy(),(3999,len(by_bird)),replace=True).mean(axis=1)
        ans["individual_bootstrap95"]=np.quantile(series,[.025,.975]).tolist()
    return ans


def results(data):
    out={}
    def contrast(v,name):
        return v[name+"_rail"]-(v[name+"_left"]+v[name+"_right"])/2
    for metric in ("alignment","crossing"):
        means=data.groupby(["bird","quarter","axis"])[metric].mean().unstack("axis")
        names=["active","former"]
        required={n:[n+"_"+s for s in ("rail","left","right")] for n in names}
        out[metric]={n:matched(means,lambda v:contrast(v,n),required[n]) for n in names}
        for n in names:
            common=means.dropna(subset=required[n])[required[n]]
            out[metric][n]["matched_axis_means"]=common.groupby(level="bird").mean().mean().to_dict()
        out[metric]["active_minus_former"]=matched(means,lambda v:contrast(v,"active")-contrast(v,"former"),
                                                    required["active"]+required["former"])
    return out


def source_file(path, url, download):
    if path.is_file():
        return
    if not download:
        raise FileNotFoundError(f"{path} is missing. Use --download to obtain the published GPS files.")
    temp = path.with_suffix(path.suffix + ".partial")
    with urlopen(url, timeout=180) as response, temp.open("wb") as dest:
        shutil.copyfileobj(response, dest)
    temp.replace(path)


def main(work, download):
    work.mkdir(parents=True, exist_ok=True)
    geom,date=axes(work)
    receipts={}; summaries={}
    for species in SPECIES:
        metadata=work/f"{species}-record.json"
        source_file(metadata, f"https://zenodo.org/api/records/{RECORDS[species]}", download)
        record=json.loads(metadata.read_bytes())
        if int(record["id"]) != RECORDS[species]:
            raise ValueError(f"Unexpected Zenodo record for {species}")
        files={f["key"]:f for f in record["files"]}
        annual=[]
        for year in YEARS:
            name=f"{species}-gps-{year}.csv.gz"
            path=work/name
            source_file(path, files[name]["links"]["self"], download)
            if "md5:"+hashlib.md5(path.read_bytes()).hexdigest()!=files[name]["checksum"]:
                raise ValueError("Native GPS checksum differs")
            s,n=steps(path)
            receipts[name]=dict(checksum=files[name]["checksum"],rows=n,local_flight_steps=len(s))
            for axis,geo in geom.items():
                b=bouts(s,geo)
                b["axis"]=axis; annual.append(b)
        data=pd.concat(annual,ignore_index=True)
        support={}
        for k,v in data.groupby("axis"):
            support[k]=dict(birds=v.bird.nunique(),bird_quarters=v[["bird","quarter"]].drop_duplicates().shape[0],
                 bouts=len(v),steps=int(v.steps.sum()),assessable_crossing_bouts=int(v.crossing.notna().sum()),
                 crossing_bouts=int(v.crossing.sum()))
        summaries[species]=dict(support=support,matched=results(data))
    frozen=DOCS/"tracked_gull_axes.json.gz"
    geometry={"osm_date":date,"frozen_axes_sha256":hashlib.sha256(frozen.read_bytes()).hexdigest(),
              "axes_km":{k:sum(l.length for l in v)/1000 for k,v in geom.items()}}
    out=dict(years=YEARS,geometry=geometry,gps_archives=receipts,species=summaries)
    (DOCS/"tracked_gull_movements.json").write_text(json.dumps(out,indent=2,allow_nan=False),encoding="utf8")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work",type=Path)
    parser.add_argument("--download", action="store_true", help="Retrieve missing files from the two versioned Zenodo records")
    args=parser.parse_args()
    main(args.work, args.download)
