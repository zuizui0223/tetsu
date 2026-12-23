"""Recompute event and corridor summaries from cached occurrence records."""
import argparse
from collections import Counter, defaultdict
from datetime import date
import gzip
import json
from pathlib import Path

import numpy as np
from pyproj import Geod, Transformer
from scipy.spatial import cKDTree
from host_larva_records import FAMILIES, HERE, HOSTS, PHASES, PIERIS, jobs, path_for
from observations import REGIONS, YEARS

GEOD = Geod(ellps="WGS84")
BANDS = ("rail", "surroundings")


class Route:
    def __init__(self, points):
        self.points = np.asarray(points)
        zone = int((np.median(self.points[:, 0]) + 180) // 6) + 1
        self.tf = Transformer.from_crs(4326, 32600 + zone, always_xy=True)
        self.tree = cKDTree(np.array(self.tf.transform(*self.points.T)).T)

    def band(self, row):
        d = self.tree.query(self.tf.transform(row["lon"], row["lat"]))[0]
        margin = row["error"] + 50
        if row["error"] <= 100:
            if d + margin <= 500:
                return "rail", d
            if d - margin >= 1000 and d + margin <= 2000:
                return "surroundings", d
        return None, d


def axes():
    points = defaultdict(list)
    for filename in ("transects_100m.json", "transects_100m_sanko.json"):
        for row in json.loads((HERE / filename).read_bytes()):
            points[row["route"]].append(row["points"][0])
    return {k: Route(v) for k, v in points.items()}


def category(row):
    if not row["family"]:
        return "unknown"
    return "butterflies" if row["family"] in FAMILIES.values() else "moths"


def overlap(first, second):
    matches = []
    for a in first:
        for b in second:
            days = abs((date.fromisoformat(a["date"]) - date.fromisoformat(b["date"])).days)
            if days > 14:
                continue
            _, _, d = GEOD.inv(a["lon"], a["lat"], b["lon"], b["lat"])
            if d + a["error"] + b["error"] <= 1000:
                matches.append([a["source"], b["source"], days, round(d)])
    return matches


def summarize(cache):
    routes = axes()
    data = defaultdict(lambda: defaultdict(list))
    adults = Counter()
    seen = set()
    manifest = []
    for job in jobs():
        route, phase, years, cell, group = job
        obj = json.loads(gzip.decompress(path_for(cache, job).read_bytes()))
        manifest.append(dict(route=route, phase=phase, cell=cell, group=group,
                             retrieved=obj["retrieved"], count=obj["count"]))
        if group == "adults":
            adults[route, phase] += obj["count"]
            continue
        assert len(obj["rows"]) == obj["count"]
        for row in obj["rows"]:
            assert row["source"] not in seen
            seen.add(row["source"])
            data[route, phase][group].append(row)
    rows = []
    local = []
    for route in REGIONS:
        for phase, years in zip(PHASES, YEARS[route[:2]]):
            groups = data[route, phase]
            larvae = groups["larvae"]
            counts = Counter(map(category, larvae))
            species = Counter(r["name"] for r in larvae if r["name"] and category(r) == "butterflies")
            known = counts["butterflies"] + counts["moths"]
            days = {(r["observer"], r["date"]) for r in larvae if r["observer"] and r["family"]}
            band_counts = {}
            for band in BANDS:
                members = defaultdict(list)
                for group in ("larvae", "hosts", "birds"):
                    for rec in groups[group]:
                        where, dist = routes[route].band(rec)
                        if where == band:
                            members[group].append(rec)
                            local.append(dict(route=route, phase=phase, band=band, group=group,
                                distance_m=round(dist), source=rec["source"], name=rec["name"],
                                date=rec["date"], error_m=rec["error"]))
                band_counts[band] = dict(larvae=len(members["larvae"]), birds=len(members["birds"]),
                    hosts=len(members["hosts"]), larva_bird_pairs=overlap(members["larvae"], members["birds"]),
                    host_pieris_pairs=overlap(members["hosts"], [r for r in members["larvae"] if r["species"] == PIERIS]))
            rows.append(dict(route=route, phase=phase, years=years, larvae=len(larvae),
                butterflies=counts["butterflies"], moths=counts["moths"], unknown=counts["unknown"],
                butterfly_species=dict(species.most_common()),
                days_observers=len(days), adults=adults[route, phase], tits=len(groups["birds"]),
                focal_hosts={v: sum(r["species"] == k for r in groups["hosts"]) for k, v in HOSTS.items()},
                pieris_rapae=sum(r["species"] == PIERIS for r in larvae),
                butterfly_fraction=counts["butterflies"]/known if known else None,
                supported=known >= 10 and len(days) >= 3, bands=band_counts))
    contrasts = []
    index = {(r["route"],r["phase"]):r for r in rows}
    for area in YEARS:
        for post in PHASES[1:]:
            subset = [index[area+"_"+side, p] for side in ("stop","live") for p in ("before",post)]
            supported = all(r["supported"] for r in subset)
            delta = None
            if supported:
                a, b, c, d = (r["butterfly_fraction"] for r in subset)
                delta = (b-a) - (d-c)
            contrasts.append(dict(area=area, post=post, difference=delta))
    return dict(rows=rows, contrasts=contrasts, local=local, manifest=manifest)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cache", type=Path)
    args = ap.parse_args()
    result = summarize(args.cache)
    (HERE/"host_larva_results.json").write_text(json.dumps(result, ensure_ascii=False, indent=2)+"\n", encoding="utf8")
