"""Build geometrically paired survey locations before using assemblage outcomes."""
import json
from collections import defaultdict
from itertools import combinations, product

import numpy as np
from shapely import STRtree, force_2d
from shapely.geometry import LineString, Point, shape
from shapely.ops import linemerge, transform

from hwi_directional_sources import GEO


def rail_class(label):
    if label == "Exploitée":
        return "active"
    if label.startswith(("Fermée", "Déclassée", "Retranchée")):
        return "former"
    return "unclassified"


def lines(path, original):
    features = json.loads(path.read_bytes())
    features = features["features"] if original else features
    geo, props = [], []
    for f in features:
        if not f.get("geometry"):
            continue
        p = f["properties"]
        g = transform(GEO.transform, force_2d(shape(f["geometry"])))
        if g.geom_type == "MultiLineString":
            g = linemerge(g)
        parts = [g] if g.geom_type == "LineString" else g.geoms
        for part in parts:
            if part.is_empty or part.length == 0:
                continue
            geo.append(part)
            props.append((str(p["codeLigne" if original else "code_ligne"]).zfill(6), rail_class(p["statut"])))
    return geo, props, STRtree(geo)


def nearest(point, source):
    geo, props, index = source
    matches = index.query(point, predicate="dwithin", distance=1030)
    if not len(matches):
        return None
    dist, k = min((point.distance(geo[j]), j) for j in matches)
    if dist > 1000 or props[k][1] == "unclassified":
        return None
    if any(j != k and point.distance(geo[j]) < dist + 30 for j in matches):
        return None
    return k


def agrees(point, identity, after):
    geo, props, index = after
    nearby = index.query(point, predicate="dwithin", distance=40)
    return {props[k] for k in nearby} == {identity}


def tangent(g, station):
    a, b = [np.array(g.interpolate(np.clip(station + shift, 0, g.length)).coords[0]) for shift in (-50,50)]
    v = b-a
    return v/np.linalg.norm(v) if np.linalg.norm(v) else np.full(2,np.nan)


def geometry_pairs(sites, before, after):
    geo, props, _ = before
    tracks = {}
    for r in sites.drop_duplicates(["lon","lat"]).itertuples():
        p = Point(r.x,r.y)
        k = nearest(p, before)
        if k is None:
            continue
        g = geo[k]
        position = g.project(p)
        center = g.interpolate(position)
        if position <= 50 or position >= g.length-50 or not agrees(center,props[k],after):
            continue
        direction = tangent(g,position)
        offset = np.array(p.coords[0])-center.coords[0]
        side = np.sign(direction[0]*offset[1]-direction[1]*offset[0])
        if abs(p.distance(center)) >= 15 and side and np.isfinite(direction).all():
            tracks[r.lon,r.lat] = (k,position,direction,side,p.distance(center))
    records = {r.Index:r for r in sites.itertuples() if (r.lon,r.lat) in tracks}
    groups = defaultdict(list)
    for i,r in records.items():
        groups[r.year,r.cell,r.observer,tracks[r.lon,r.lat][0]].append(i)
    triples = []
    for (year,cell,_,k), ids in groups.items():
        along,across = defaultdict(list),defaultdict(list)
        for i,j in combinations(ids,2):
            a,b=records[i],records[j]
            if abs(a.early_date-b.early_date)>7 or abs(a.late_date-b.late_date)>7:
                continue
            v = np.array([b.x-a.x,b.y-a.y])
            length = np.linalg.norm(v)
            if not 300 <= length <= 2000:
                continue
            u,w = tracks[a.lon,a.lat],tracks[b.lon,b.lat]
            cosines = [abs(v @ s[2])/length for s in (u,w)]
            seg = LineString([(a.x,a.y),(b.x,b.y)])
            if min(cosines)>=np.cos(np.pi/6) and u[3]==w[3] and seg.disjoint(geo[k]):
                direction=along
            elif max(cosines)<=0.5 and u[3]!=w[3] and seg.crosses(geo[k]) and seg.intersection(geo[k]).geom_type=="Point":
                direction=across
            else:
                continue
            direction[i].append((j,length))
            direction[j].append((i,length))
        for i in along.keys() & across.keys():
            for (j,da),(q,dc) in product(along[i],across[i]):
                a,c=records[j],records[q]
                if max(da,dc)/min(da,dc)>1.25 or abs(a.early_date-c.early_date)>7 or abs(a.late_date-c.late_date)>7:
                    continue
                tr=[tracks[records[h].lon,records[h].lat] for h in (i,j,q)]
                gap=abs(tr[1][4]-tr[2][4])
                if gap>250:
                    continue
                triples.append(dict(i=i,j=j,q=q,year=year,cell=cell,k=k,route=props[k][0],
                                    status=props[k][1],da=da,dc=dc,offset_gap=gap,
                                    lo=min(t[1] for t in tr),hi=max(t[1] for t in tr)))
    return triples, len(records)
