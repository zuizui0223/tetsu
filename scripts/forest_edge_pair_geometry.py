"""Select actual along or crossing pairs without using observations of species."""

from collections import defaultdict
import hashlib
import numpy as np
from scipy.spatial import cKDTree
from shapely.geometry import LineString, Point
from hwi_directional_geometry import agrees, nearest, tangent


def pairs(g, src, after):
    groups = defaultdict(list)
    states = {}
    cache = {}
    for i, row in g.iterrows():
        xy = tuple(row[["x", "y"]])
        if xy not in cache:
            p = Point(xy)
            k = nearest(p, src)
            state = None
            if k is not None:
                line = src[0][k]
                s = line.project(p)
                center = line.interpolate(s)
                off = p.distance(center)
                if (
                    50 < s < line.length - 50
                    and 15 <= off <= 1000
                    and agrees(center, src[1][k], after)
                ):
                    u = tangent(line, s)
                    v = np.array(xy) - np.array(center.coords[0])
                    side = np.sign(u[0] * v[1] - u[1] * v[0])
                    if side and np.isfinite(u).all():
                        state = (k, s, off, u, side)
            cache[xy] = state
        if cache[xy] is not None:
            states[i] = cache[xy]
            groups[row.year, row.cell, row.observer, states[i][0]].append(i)
    result = []
    for (year, cell, _, k), ids in groups.items():
        xy = g.loc[ids, ["x", "y"]].to_numpy()
        for ii, jj in sorted(cKDTree(xy).query_pairs(2000)):
            i, j = ids[ii], ids[jj]
            v = xy[jj] - xy[ii]
            dist = float(np.linalg.norm(v))
            if dist < 300 or abs(g.at[i, "doy"] - g.at[j, "doy"]) > 7:
                continue
            _, a, oa, ua, sa = states[i]
            _, b, ob, ub, sb = states[j]
            axis = np.abs(np.array([ua, ub]) @ v / dist)
            seg = LineString([xy[ii], xy[jj]])
            if sa == sb and min(axis) >= np.cos(np.pi / 6) and seg.disjoint(src[0][k]):
                direction = "along"
            elif (
                sa != sb
                and max(axis) <= 0.5
                and seg.crosses(src[0][k])
                and seg.intersection(src[0][k]).geom_type == "Point"
            ):
                direction = "across"
            else:
                continue
            result.append(
                dict(
                    i=i,
                    j=j,
                    k=k,
                    cell=cell,
                    year=year,
                    status=src[1][k][1],
                    route=src[1][k][0],
                    lo=min(a, b),
                    hi=max(a, b),
                    offset=[oa, ob],
                    dist=dist,
                    direction=direction,
                )
            )
    return result


def pack_pair(region, c, sample, cover):
    return dict(
        region=region,
        cell=list(map(int, c["cell"])),
        year=int(c["year"]),
        status=c["status"],
        route=c["route"],
        direction=c["direction"],
        distance_m=round(c["dist"], 2),
        offset_m=np.round(c["offset"], 2).tolist(),
        cover=np.array(cover).tolist(),
        events=sample.eventID.astype(str).tolist(),
        dates=sample.date.tolist(),
        xy=sample[["lon", "lat"]].values.tolist(),
        team=hashlib.sha256(str(sample.observer.iloc[0]).encode()).hexdigest()[:16],
    )
