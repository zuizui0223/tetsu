"""Three consecutive GPS fixes along real railways and paired reference lines."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import shapely as sh

import analyze_belgian_rail_flights as be
import analyze_savannah_vulture_rail as us


def triplets(steps):
    nxt = steps.shift(-1)
    joined = (steps.bird.eq(nxt.bird) & steps.tag.eq(nxt.tag) & steps.end_time.eq(nxt.time)
              & steps.u.eq(nxt.x) & steps.v.eq(nxt.y)
              & steps.quarter.eq(nxt.end_time.dt.to_period("Q").astype(str)))
    total = steps.length + nxt.length
    duration = (nxt.end_time - steps.time).dt.total_seconds()
    keep = joined & total.between(400, 1200) & duration.between(0, 300)
    return steps.loc[keep].assign(end_x=nxt.u[keep], end_y=nxt.v[keep],
                                   travelled=total[keep]).reset_index(drop=True)


def encounters(triples, reaches, keep_paths=False, sides=us.SIDES):
    points = sh.points(triples.x, triples.y)
    collected = []
    keys = ["bird", "quarter", "reach"]
    for side in sides:
        parts = [(i, line) for i, reach in enumerate(reaches) for line in reach[side]]
        ids = np.array([i for i, line in parts])
        lines = np.array([line for i, line in parts], dtype=object)
        ix, dist = sh.STRtree(lines).query_nearest(points, return_distance=True,
                                                   max_distance=150, all_matches=False)
        selected = lines[ix[1]]
        start = sh.line_locate_point(selected, points[ix[0]])
        lengths = sh.length(selected)
        eligible = (dist >= 25) & (start >= 300) & (lengths - start >= 300)
        z = triples.iloc[ix[0, eligible]].copy()
        z["reach"] = ids[ix[1, eligible]]
        z["part"] = ix[1, eligible]
        z["s0"] = start[eligible]
        z = z.sort_values(keys + ["time"])
        gap = z.groupby(keys).time.diff().dt.total_seconds()
        z = z[gap.isna() | gap.gt(600)].copy()
        line = lines[z.part.to_numpy(dtype=int)]
        mid = sh.points(z.u, z.v)
        end = sh.points(z.end_x, z.end_y)
        s1 = sh.line_locate_point(line, mid)
        s2 = sh.line_locate_point(line, end)
        delta = np.abs(s2 - z.s0)
        z["follow"] = ((sh.distance(mid, line) <= 150) & (sh.distance(end, line) <= 150)
                       & ((s1-z.s0)*(s2-s1) > 0) & (delta >= 300) & (delta >= .85*z.travelled))
        # An oblique crossing can pass the corridor rule. Check each local leg and side separately.
        signs = []
        for loc,xy in ((z.s0.to_numpy(),sh.points(z.x,z.y)),(s1,mid),(s2,end)):
            anchor = sh.line_interpolate_point(line,loc)
            a = sh.line_interpolate_point(line,np.maximum(0,loc-10))
            b = sh.line_interpolate_point(line,np.minimum(sh.length(line),loc+10))
            cross = ((sh.get_x(b)-sh.get_x(a))*(sh.get_y(xy)-sh.get_y(anchor))
                     -(sh.get_y(b)-sh.get_y(a))*(sh.get_x(xy)-sh.get_x(anchor)))
            signs.append(np.sign(cross))
        cosine = np.cos(np.deg2rad(30))
        z["one_side"] = (z.follow & (signs[0]*signs[1]>0) & (signs[0]*signs[2]>0)
                         & (np.abs(s1-z.s0)>=cosine*z.length)
                         & (np.abs(s2-s1)>=cosine*(z.travelled-z.length)))
        z["side"] = side
        extra = ["time","x","y","u","v","end_x","end_y","travelled","part","s0"] if keep_paths else []
        collected.append(z[keys + ["side", "follow","one_side"] + extra])
    return pd.concat(collected, ignore_index=True)


def summarize(data, metric="follow"):
    out, _ = us.summarize(data, metric)
    keys = ["bird", "quarter", "reach"]
    common = data.groupby(keys + ["side"]).size().unstack().reindex(columns=us.SIDES).dropna().index
    matched = data.set_index(keys)
    out["successes_on_matched_support"] = {s: int(matched.loc[matched.index.isin(common)
                                                            & matched.side.eq(s), metric].sum())
                                            for s in us.SIDES}
    return out


def example_path(data, reaches, same_side):
    """A qualifying flight near the median travel length, in anonymous local coordinates."""
    keys = ["bird","quarter","reach"]
    common = data.groupby(keys+["side"]).size().unstack().reindex(columns=us.SIDES).dropna().index
    real = data[data.side.eq("rail") & data.follow & data.one_side.eq(same_side)].set_index(keys)
    real = real.loc[real.index.isin(common)].reset_index()
    selected = real.assign(dev=(real.travelled-real.travelled.median()).abs()).sort_values(["dev","time"]).iloc[0]
    line = [part for reach in reaches for part in reach["rail"]][int(selected.part)]
    s0 = selected.s0
    s2 = line.project(sh.Point(selected.end_x,selected.end_y))
    direction = np.sign(s2-s0)
    origin = np.array(line.interpolate(s0).coords[0])
    tangent = np.array(line.interpolate(s0+10).coords[0])-np.array(line.interpolate(s0-10).coords[0])
    tangent *= direction/np.linalg.norm(tangent)
    rotation = np.column_stack((tangent,[-tangent[1],tangent[0]]))
    def local(coords):
        return np.round((np.asarray(coords)-origin) @ rotation,1).tolist()
    chainage = np.linspace(max(0,min(s0,s2)-150), min(line.length,max(s0,s2)+150),100)
    return dict(fixes_relative_m=local([[selected.x,selected.y],[selected.u,selected.v],
                                        [selected.end_x,selected.end_y]]),
                rail_relative_m=local([line.interpolate(v).coords[0] for v in chainage]),
                travelled_m=round(selected.travelled,1), along_rail_m=round(abs(s2-s0),1))


def run_us(work):
    frozen = json.loads((be.DOCS/"low_hwi_savannah_results.json").read_bytes())
    assert us.checksum(work/us.GPS, "md5") == frozen["gps_md5"]
    assert all(us.checksum(work/(c+".zip"), "sha256") == h for c,h in frozen["tiger2015_sha256"].items())
    reaches, _ = us.railway_reaches(work)
    cols = ["timestamp","individual-local-identifier","tag-local-identifier","location-long","location-lat",
            "visible","manually-marked-outlier","sensor-type","individual-taxon-canonical-name",
            "gps:hdop","gps:satellite-count"]
    source = pd.read_csv(work/us.GPS, usecols=cols, low_memory=False)
    out = {}
    for species in us.SPECIES:
        s, counts = us.movement_steps(source.loc[source["individual-taxon-canonical-name"].eq(species)].copy())
        t = triplets(s)
        show_path = species=="Coragyps atratus"
        data = encounters(t,reaches,keep_paths=show_path)
        out[species] = dict(raw_fixes=counts["raw_rows"], eligible_triplets=len(t),
                            mapped=summarize(data),single_side=summarize(data,"one_side"))
        if show_path:
            out[species]["illustrated_paths"] = {label:example_path(data,reaches,flag) for label,flag in
                                                 (("single_side",True),("broader_rule_only",False))}
    return out


def run_be(work):
    axes, _ = be.axes(work)
    frozen = json.loads((be.DOCS/"tracked_gull_movements.json").read_bytes())
    assert us.checksum(be.DOCS/"tracked_gull_axes.json.gz", "sha256") == frozen["geometry"]["frozen_axes_sha256"]
    out = {}
    for species in be.SPECIES:
        records = []
        counts = triples = 0
        for year in be.YEARS:
            name = f"{species}-gps-{year}.csv.gz"
            assert "md5:"+us.checksum(work/name,"md5") == frozen["gps_archives"][name]["checksum"]
            s, n = be.steps(work/name)
            t = triplets(s)
            counts += n
            triples += len(t)
            for route in ("active","former"):
                e = encounters(t, [{side: axes[route+"_"+side] for side in us.SIDES}])
                records.append(e.assign(route=route))
        data = pd.concat(records, ignore_index=True)
        pivot = data.groupby(["bird","quarter","route","side"]).follow.mean().unstack(["route","side"])
        required = [(route, side) for route in ("active","former") for side in us.SIDES]
        def excess(frame, route):
            return frame[route,"rail"] - (frame[route,"left"] + frame[route,"right"])/2
        diff = be.matched(pivot.reindex(columns=pd.MultiIndex.from_tuples(required)),
                          lambda v: excess(v,"active")-excess(v,"former"), required)
        out[species] = dict(raw_fixes=counts, eligible_triplets=triples, active_minus_former=diff,
                            **{r:summarize(data.loc[data.route.eq(r)]) for r in ("active","former")})
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("region", choices=["us","be"])
    parser.add_argument("cache", type=Path)
    args = parser.parse_args()
    results = (run_us if args.region=="us" else run_be)(args.cache)
    (be.DOCS/f"sustained_flights_{args.region}.json").write_text(
        json.dumps(results, indent=2, allow_nan=False), encoding="utf8")
