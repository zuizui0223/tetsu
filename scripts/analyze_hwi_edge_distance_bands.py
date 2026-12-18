"""Compare directional species sharing within identical predeclared endpoint-distance strata."""

import argparse
from collections import Counter, defaultdict
from itertools import combinations
import json, math
import numpy as np
import pandas as pd
from shapely.geometry import LineString, Point
from shapely.ops import transform
from pyproj import Transformer
from bird_first_direction import groups_and_aliases
from hwi_edge_band_sources import WORK, SOURCE
from match_forest_edge_surveys import (
    expand,
    distance,
    measured,
    retain,
    summary,
    groups_for,
)

EDGES = (100, 250, 500, 750)
ARMS = ("forest_edge", "active", "open_former", "closed_former")


def load(p):
    return json.loads(p.read_bytes())


def band(v):
    if not 15 <= v <= 1000:
        raise ValueError(v)
    return sum(v >= z for z in EDGES)


def pack(r):
    e = expand(r)
    e["bands"] = tuple(band(v) for v in r["offset_m"])
    e["key"] = (tuple(e["cell"]), e["year"], tuple(sorted(e["bands"])))
    return e


def same_edge_at_shared_station(a, b, xy):
    if a["status"] != "forest_edge":
        return a["route"] == b["route"]
    tr = Transformer.from_crs(
        4326,
        (32600 if xy[1] >= 0 else 32700) + int((xy[0] + 180) // 6) + 1,
        always_xy=True,
    )
    site = Point(tr.transform(*xy))
    geom = [transform(tr.transform, LineString(r["edge_lonlat"])) for r in (a, b)]
    feet = [g.interpolate(g.project(site)) for g in geom]
    return (
        feet[0].distance(feet[1]) <= 20
        and abs(
            a["offset_m"][a["xy"].index(list(xy))]
            - b["offset_m"][b["xy"].index(list(xy))]
        )
        <= 20
    )


def balance(a, b, allow_shared=False):
    if (
        a["key"] != b["key"]
        or max(a["days"] + b["days"]) - min(a["days"] + b["days"]) > 7
    ):
        return None
    overlap = a["locations"] & b["locations"]
    if overlap:
        if not allow_shared or len(overlap) != 1:
            return None
        common = next(iter(overlap))
        i = a["xy"].index(list(common))
        j = b["xy"].index(list(common))
        if a["events"][i] != b["events"][j] or not same_edge_at_shared_station(
            a, b, common
        ):
            return None
    ratio = max(a["distance_m"], b["distance_m"]) / min(
        a["distance_m"], b["distance_m"]
    )
    if ratio > 1.25:
        return None
    best = None
    for ix in ([0, 1], [1, 0]):
        if overlap and ix[i] != j:
            continue
        if any(a["bands"][i] != b["bands"][j] for i, j in enumerate(ix)):
            continue
        cv = np.abs(a["cover_arr"] - b["cover_arr"][ix])
        off = np.abs(a["offset_arr"] - b["offset_arr"][ix])
        if cv.max() > 0.25 or off.max() > 250:
            continue
        score = math.log(ratio) / math.log(1.25) + cv.mean() / 0.25 + off.mean() / 250
        if best is None or score < best[0]:
            best = (float(score), ix[0] != 0)
    return best


def stratum_sets(rows):
    strata = defaultdict(lambda: defaultdict(list))
    opts = []
    for r in rows:
        strata[r["status"], r["key"]][r["direction"]].append(r)
    for (arm, (cell, y, bins)), directions in strata.items():
        for a in directions["along"]:
            for b in directions["across"]:
                cost = balance(a, b, True)
                if cost is None:
                    continue
                locations = a["locations"] | b["locations"]
                km = distance(a["center"], b["center"])
                rank = (
                    a["team"] != b["team"],
                    len(locations),
                    km,
                    cost[0],
                    a["events"],
                    b["events"],
                )
                opts.append(
                    dict(
                        status=arm,
                        cell=cell,
                        year=y,
                        bins=bins,
                        along=a,
                        across=b,
                        locations=locations,
                        flip=cost[1],
                        rank=rank,
                        same_team=a["team"] == b["team"],
                        km=km,
                        days=a["days"] + b["days"],
                    )
                )
    return opts


def between(a, b):
    if (
        a["cell"] != b["cell"]
        or a["year"] != b["year"]
        or a["bins"] != b["bins"]
        or a["locations"] & b["locations"]
    ):
        return None
    if max(a["days"] + b["days"]) - min(a["days"] + b["days"]) > 7:
        return None
    bal = [balance(a[k], b[k]) for k in ("along", "across")]
    if None in bal:
        return None
    team = len({o[k]["team"] for o in (a, b) for k in ("along", "across")}) == 1
    km = np.mean(
        [distance(a[k]["center"], b[k]["center"]) for k in ("along", "across")]
    )
    return dict(
        left=a,
        right=b,
        year=a["year"],
        cell=a["cell"],
        locations=a["locations"] | b["locations"],
        same_team=team,
        swaps=[q[1] for q in bal],
        rank=(not team, km, sum(q[0] for q in bal), a["rank"], b["rank"]),
    )


def geometry(s):
    return dict(
        status=s["status"],
        cell=list(s["cell"]),
        year=s["year"],
        bands=list(s["bins"]),
        n_locations=len(s["locations"]),
        pairs={k: s[k]["events"] for k in ("along", "across")},
    )


def effects(s, f, g, aliases, name):
    row = measured(s, f, g, aliases)
    row.update(
        bands=list(s["bins"]),
        n_locations=len(s["locations"]),
        map_evidence=[
            s[k].get("rail_evidence", "annual_land_cover") for k in ("along", "across")
        ],
    )
    if name == "nz":
        row["same_team"] = None
    return row


def coordinates(g):
    return sorted((list(c), y) for c, y in g)


def run(name, groups, aliases, at_crossing=False):
    forest = load(WORK / (name + "_forest.json"))
    tracks = load(WORK / (name + "_rail_pairs.json"))["rows"]
    allowed = {}
    if at_crossing:
        allowed = {
            (tuple(r["events"]), r["status"]): r["degrees"]
            for r in load(WORK / (name + "_angles.json"))
        }
    rows = [
        pack(r)
        for r in forest + tracks
        if r["status"] in ARMS
        and (
            not at_crossing
            or r["direction"] != "across"
            or (allowed[(tuple(r["events"]), r["status"])] or 0) >= 60
        )
    ]
    f = pd.read_pickle(WORK / (name + "_panel.pkl")).set_index("eventID")
    alias = groups_for(name, groups, aliases)
    sets = stratum_sets(rows)
    selected = {}
    index = defaultdict(lambda: defaultdict(list))
    for r in rows:
        index[r["key"], r["direction"]][r["status"]].append(r)
    for arm in ARMS:
        choices = [s for s in sets if s["status"] == arm]
        obs = [effects(z, f, groups, alias, name) for z in retain(choices)]
        by_type = {}
        for n in [3, 4]:
            z = [
                effects(s, f, groups, alias, name)
                for s in retain([q for q in choices if len(q["locations"]) == n])
            ]
            by_type[str(n)] = summary(z)
        same_band = [v for v in choices if v["bins"][0] == v["bins"][1]]

        def read_opts(opts):
            return [effects(x, f, groups, alias, name) for x in retain(opts)]

        equal_rows = read_opts(same_band)
        by_band = {
            str(k): summary(read_opts([v for v in same_band if v["bins"] == (k, k)]))
            for k in range(5)
        }
        per_year = {
            str(y): summary([v for v in obs if v["year"] == y])
            for y in sorted(f.year.unique())
        }
        selected[arm] = dict(
            directional_pairs=dict(
                Counter(r["direction"] for r in rows if r["status"] == arm)
            ),
            eligible_sets=len(choices),
            summary=summary(obs),
            all_points_single_band=dict(
                summary=summary(equal_rows), by_band=by_band, observations=equal_rows
            ),
            per_year=per_year,
            by_design_separate_selection=by_type,
            observations=obs,
            cells_including_empty_union=coordinates(
                {(s["cell"], s["year"]) for s in choices}
            ),
        )
    both = {}
    for A, B in combinations(ARMS, 2):
        cnt = Counter()
        opp = defaultdict(set)
        sets1 = defaultdict(lambda: defaultdict(list))
        for (key, direction), arms in index.items():
            for a in arms[A]:
                for b in arms[B]:
                    bal = balance(a, b)
                    if bal is not None:
                        cnt[direction] += 1
                        opp[direction].add((key[0], key[1]))
        for s in sets:
            sets1[s["cell"], s["year"], s["bins"]][s["status"]].append(s)
        opts = [
            w
            for arms in sets1.values()
            for a in arms[A]
            for b in arms[B]
            if (w := between(a, b)) is not None
        ]
        matches = []
        for w in retain(opts):
            left, right = [
                effects(w[k], f, groups, alias, name) for k in ("left", "right")
            ]
            metrics = {
                k: None if left[k] is None or right[k] is None else left[k] - right[k]
                for k in ("low", "high", "diff")
            }
            matches.append(
                dict(
                    left=left,
                    right=right,
                    cell=list(w["cell"]),
                    year=w["year"],
                    cross_endpoint_swap=w["swaps"],
                    same_team=None if name in ("nz", "au") else w["same_team"],
                    **metrics,
                )
            )
        both[A + "_minus_" + B] = dict(
            one_direction_matches=dict(cnt),
            one_direction_cell_years={k: coordinates(v) for k, v in opp.items()},
            both_directions_any_strata_cell_years=coordinates(
                opp["along"] & opp["across"]
            ),
            eligible_sets=len(opts),
            summary=summary(matches),
            observations=matches,
        )
    # All four can overlap only if every arm has an eligible directional contrast in the identical cell, year and endpoint stratum.
    common = defaultdict(set)
    for s in sets:
        common[s["cell"], s["year"], s["bins"]].add(s["status"])
    full = [k for k, v in common.items() if v == set(ARMS)]
    quads = []
    from itertools import product

    for cell, y, bins in full:
        rr = [
            [
                s
                for s in sets
                if (s["cell"], s["year"], s["bins"], s["status"]) == (cell, y, bins, a)
            ]
            for a in ARMS
        ]
        for q in product(*rr):
            if all(between(a, b) is not None for a, b in combinations(q, 2)):
                quads.append([geometry(s) for s in q])
    return dict(
        visits=len(f),
        cells=len(set(f.cell)),
        years=sorted(map(int, f.year.unique())),
        arms=selected,
        comparisons=both,
        four_way_eligible=quads,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--at-crossing", action="store_true")
    p.add_argument("regions", nargs="+")
    args = p.parse_args()
    groups, aliases = groups_and_aliases(
        SOURCE / "bbs_replication/avonet_official.xlsx"
    )
    for name in args.regions:
        z = run(name, groups, aliases, args.at_crossing)
        (
            WORK / (name + ("_cross" if args.at_crossing else "") + "_band_result.json")
        ).write_text(json.dumps(z, ensure_ascii=False), encoding="utf8")
        print(name, {a: v["summary"] for a, v in z["arms"].items()}, flush=True)
