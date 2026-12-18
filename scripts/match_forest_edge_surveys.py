"""Match along and across station pairs before restoring HWI group incidence."""

from collections import defaultdict, Counter
from datetime import date
from itertools import combinations
from pathlib import Path
import argparse, json, math
import numpy as np
import pandas as pd
from scipy.stats import t
from bird_first_direction import groups_and_aliases

DOC = Path(__file__).resolve().parents[1] / "docs" / "railway_edges"


def load_json(p):
    return json.loads(p.read_bytes())


def expand(r):
    r = dict(r)
    r["days"] = [date.fromisoformat(s).toordinal() for s in r["dates"]]
    r["locations"] = {tuple(x) for x in r["xy"]}
    r["cover_arr"] = np.array(r["cover"])
    r["offset_arr"] = np.array(r["offset_m"])
    r["center"] = np.mean(r["xy"], axis=0)
    return r


def distance(x, y):
    dx = (x[0] - y[0]) * math.cos(math.radians(0.5 * (x[1] + y[1])))
    return 111.195 * math.hypot(dx, x[1] - y[1])


def comparable(a, b):
    if max(a["days"] + b["days"]) - min(a["days"] + b["days"]) > 7:
        return None
    if a["locations"] & b["locations"]:
        return None
    ratio = max(a["distance_m"], b["distance_m"]) / min(
        a["distance_m"], b["distance_m"]
    )
    if ratio > 1.25:
        return None
    best = None
    for swap in (False, True):
        ix = [1, 0] if swap else [0, 1]
        dveg = np.abs(a["cover_arr"] - b["cover_arr"][ix])
        doff = np.abs(a["offset_arr"] - b["offset_arr"][ix])
        if np.max(dveg) > 0.25 or max(doff) > 250:
            continue
        cost = (
            np.mean(dveg) / 0.25
            + np.mean(doff) / 250
            + math.log(ratio) / math.log(1.25)
        )
        if best is None or cost < best[0]:
            best = (float(cost), swap)
    return best


def make_sets(rows):
    grouped = defaultdict(lambda: defaultdict(list))
    sets = []
    for row in rows:
        r = expand(row)
        grouped[(r["status"], tuple(r["cell"]), r["year"])][r["direction"]].append(r)
    for (status, cell, year), directions in grouped.items():
        for a in directions["along"]:
            for b in directions["across"]:
                bal = comparable(a, b)
                if bal is None or len(a["locations"] | b["locations"]) != 4:
                    continue
                km = distance(a["center"], b["center"])
                rank = (a["team"] != b["team"], km, bal[0], a["events"], b["events"])
                sets.append(
                    dict(
                        status=status,
                        cell=cell,
                        year=year,
                        along=a,
                        across=b,
                        flip=bal[1],
                        rank=rank,
                        locations=a["locations"] | b["locations"],
                        same_team=a["team"] == b["team"],
                        km=km,
                        days=a["days"] + b["days"],
                    )
                )
    return sets


def retain(sets, key="rank"):
    chosen = []
    used = set()
    for s in sorted(sets, key=lambda z: z[key]):
        keys = {(s["year"], xy) for xy in s["locations"]}
        if not keys & used:
            chosen.append(s)
            used.update(keys)
    return chosen


def exposed(g, arm):
    return [r for r in g if r["status"] == arm]


def joint(sets, left, right):
    lr = defaultdict(lambda: defaultdict(list))
    for s in sets:
        lr[s["cell"], s["year"]][s["status"]].append(s)
    options = []
    for (cell, y), arms in lr.items():
        for a in arms[left]:
            for b in arms[right]:
                if (
                    a["locations"] & b["locations"]
                    or max(a["days"] + b["days"]) - min(a["days"] + b["days"]) > 7
                ):
                    continue
                br = [comparable(a[k], b[k]) for k in ("along", "across")]
                if None in br:
                    continue
                team = (
                    len(
                        {a[k]["team"] for k in ("along", "across")}
                        | {b[k]["team"] for k in ("along", "across")}
                    )
                    == 1
                )
                ks = (
                    sum(
                        distance(a[k]["center"], b[k]["center"])
                        for k in ("along", "across")
                    )
                    / 2
                )
                options.append(
                    dict(
                        cell=cell,
                        year=y,
                        a=a,
                        b=b,
                        same_team=team,
                        km=ks,
                        locations=a["locations"] | b["locations"],
                        rank=(
                            not team,
                            ks,
                            sum(x[0] for x in br),
                            a["rank"],
                            b["rank"],
                        ),
                    )
                )
    return options


def groups_for(region, groups, alias):
    if region.startswith("fr") or region == "fi":
        return {}
    v = dict(alias)
    if region == "tw":
        v.update(
            {
                "Streptopelia chinensis": "Spilopelia chinensis",
                "Copsychus malabaricus": "Kittacincla malabarica",
            }
        )
    return v


def incidence(events, frame, groups, aliases):
    species = [{aliases.get(sp, sp) for sp in frame.at[ev, "species"]} for ev in events]
    return [
        [len((species[0] & gp) & species[1]), len((species[0] | species[1]) & gp)]
        for gp in groups
    ]


def measured(s, f, groups, alias):
    union = {
        k: incidence(s[k]["events"], f, groups, alias) for k in ("along", "across")
    }
    e = {k: s[k]["events"] for k in union}
    metrics = []
    for group in (0, 1):
        (a, b), (c, d) = [union[k][group] for k in ("along", "across")]
        metrics.append(a / b - c / d if b and d else None)
    selected = {}
    for k in union:
        selected[k] = {
            v: s[k][v]
            for v in ("route", "distance_m", "offset_m", "cover", "dates", "xy", "team")
        }
        if "edge_lonlat" in s[k]:
            selected[k]["edge_lonlat"] = s[k]["edge_lonlat"]
    return dict(
        cell=list(s["cell"]),
        year=s["year"],
        status=s["status"],
        events=e,
        counts=union,
        low=metrics[0],
        high=metrics[1],
        diff=metrics[0] - metrics[1] if None not in metrics else None,
        same_team=None if s["along"]["region"] == "au" else s["same_team"],
        same_feature=(s["along"]["route"] == s["across"]["route"])
        if s["status"] != "forest_edge"
        else None,
        between_pair_midpoints_km=round(s["km"], 3),
        endpoint_swap=s["flip"],
        geometry=selected,
    )


def summary(rows):
    ok = [r for r in rows if r["diff"] is not None]
    if not ok:
        return dict(selected=len(rows), estimable=0, cells=0)
    frame = pd.DataFrame(ok)
    frame["cell"] = frame.cell.map(tuple)
    z = (
        frame.groupby(["cell", "year"])[["low", "high", "diff"]]
        .mean()
        .groupby("cell")
        .mean()
    )
    out = dict(
        selected=len(rows),
        estimable=len(ok),
        cells=len(z),
        same_team=None
        if all(r["same_team"] is None for r in ok)
        else sum(bool(r["same_team"]) for r in ok),
    )
    for k in z:
        m = float(z[k].mean())
        out[k] = m
        if len(z) >= 5:
            h = float(t.ppf(0.975, len(z) - 1) * z[k].sem())
            out[k + "_ci"] = [m - h, m + h]
    return out


def run(work, region, mode, groups, alias):
    f = pd.read_pickle(
        work / (region + ("_extra" if mode == "extra" else "_panel") + ".pkl")
    ).set_index("eventID")
    if not f.index.is_unique:
        raise ValueError("Duplicated visits")
    forest = load_json(
        work
        / (region + ("_extra" if mode == "extra" else "") + "_pairs_candidates.json")
    )["candidates"]
    rails = (
        load_json(work / (region + "_rail_pairs.json"))["rows"]
        if mode == "panel"
        else []
    )
    sets = make_sets(rails + forest)
    aliases = groups_for(region, groups, alias)
    results = {}
    rows = []
    for arm in ["forest_edge", "active", "open_former", "closed_former"]:
        options = exposed(sets, arm)
        chosen = [measured(v, f, groups, aliases) for v in retain(options)]
        info = summary(chosen)
        strict = (
            [
                measured(v, f, groups, aliases)
                for v in retain([s for s in options if s["same_team"]])
            ]
            if region != "au"
            else []
        )
        results[arm] = dict(
            pairs=dict(
                Counter(r["direction"] for r in rails + forest if r["status"] == arm)
            ),
            eligible_sets=len(options),
            summary=info,
            identified_same_team=summary(strict) if region != "au" else None,
        )
        rows.extend(chosen)
    compares = {}
    if mode == "panel":
        for a, b in combinations(
            ["forest_edge", "active", "open_former", "closed_former"], 2
        ):
            options = joint(sets, a, b)
            chosen = retain(options)
            out = []
            for s in chosen:
                aa, bb = [measured(s[k], f, groups, aliases) for k in ("a", "b")]
                metric = {
                    k: None if (aa[k] is None or bb[k] is None) else aa[k] - bb[k]
                    for k in ("low", "high", "diff")
                }
                out.append(
                    dict(
                        cell=list(s["cell"]),
                        year=s["year"],
                        left=aa,
                        right=bb,
                        same_team=None if region == "au" else s["same_team"],
                        **metric,
                    )
                )
            compares[a + "_minus_" + b] = dict(
                eligible_sets=len(options), summary=summary(out), rows=out
            )
    return dict(arms=results, comparisons=compares, rows=rows)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work", type=Path, default=Path("../forest_edge_hwi"))
    ap.add_argument(
        "--avonet", type=Path, default=Path("../bbs_replication/avonet_official.xlsx")
    )
    ap.add_argument("--mode", choices=["panel", "extra"], default="panel")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("regions", nargs="+")
    a = ap.parse_args()
    gg, aa = groups_and_aliases(a.avonet)
    res = {}
    for r in a.regions:
        res[r] = run(a.work, r, a.mode, gg, aa)
        print(r, {k: v["summary"] for k, v in res[r]["arms"].items()}, flush=True)
    a.out.write_text(
        json.dumps(res, ensure_ascii=False, indent=2) + "\n", encoding="utf8"
    )
