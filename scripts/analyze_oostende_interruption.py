"""Match GPS flight encounters to the documented Oostende passenger-service interruption."""

import argparse
import hashlib
import json
from pathlib import Path

import analyze_belgian_rail_flights as be
import numpy as np
import pandas as pd
import shapely as sh
from analyze_sustained_rail_flights import encounters, triplets
from shapely.geometry import shape
from shapely.ops import transform

START = pd.Timestamp("2021-10-30")
PERIODS = {"before": -14, "works": 0, "after": 14}
TERMINALS = {"OOSTENDE": "50A", "BLANKENBERGE": "51", "ZEDELGEM": "66"}
ROUTES = ("50A", "51", "66", "62")
SOURCES = {"HG_OOSTENDE": 10054230, "LBBG_ZEEBRUGGE": 12336021, "DELTATRACK": 22102508}


def checksum(path, algorithm):
    h = hashlib.new(algorithm)
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1048576), b""):
            h.update(chunk)
    return h.hexdigest()


def windows():
    return {
        period: pd.date_range(START + pd.Timedelta(days=offset), periods=9)
        for period, offset in PERIODS.items()
    }


def route_axes(work):
    original, _ = be.axes(work)
    features = json.loads((be.DOCS / "oostende_continuing_lines.geojson").read_bytes())[
        "features"
    ]
    line = sh.line_merge(
        sh.union_all(
            [
                transform(be.CRS.transform, shape(f["geometry"]))
                for f in features
                if f["properties"]["label"] == "51"
            ]
        )
    )
    if line.geom_type != "LineString":
        raise ValueError("Expected one continuous route to Blankenberge")
    zedelgem = sh.line_merge(
        sh.union_all(
            [
                transform(be.CRS.transform, shape(f["geometry"]))
                for f in features
                if f["properties"]["label"] == "66"
                and f["properties"]["ls_id"] in (77, 440)
            ]
        )
    )
    return {
        "50A": original["active_rail"],
        "51": [line],
        "66": be.parts(zedelgem),
        "62": original["former_rail"],
    }


def actual_trips(cache):
    keep = ["DATDEP", "TRAIN_NO", "PTCAR_LG_NM_NL"]
    for suffix in ["ARR", "DEP"]:
        keep.extend([f"REAL_TIME_{suffix}", f"REAL_DATE_{suffix}"])
    data = []
    files = {}
    for month in ["202110", "202111"]:
        path = cache / f"{month}.csv"
        rows = 0
        for part in pd.read_csv(
            path, encoding="latin1", usecols=keep, dtype=str, chunksize=200000
        ):
            rows += len(part)
            data.append(part[part.PTCAR_LG_NM_NL.isin(["BRUGGE", *TERMINALS])])
        files[month] = {"rows": rows, "sha256": checksum(path, "sha256")}
    stops = pd.concat(data, ignore_index=True)
    for side in ["ARR", "DEP"]:
        stamp = stops[f"REAL_DATE_{side}"] + " " + stops[f"REAL_TIME_{side}"]
        stops[side] = pd.to_datetime(stamp, format="%d%b%Y %H:%M:%S", errors="raise")
    results = {}
    for terminal, route in TERMINALS.items():
        journeys = []
        for origin, dest in [(terminal, "BRUGGE"), ("BRUGGE", terminal)]:
            keys = ["DATDEP", "TRAIN_NO"]
            dep = stops.loc[stops.PTCAR_LG_NM_NL.eq(origin), keys + ["DEP"]].dropna()
            arr = stops.loc[stops.PTCAR_LG_NM_NL.eq(dest), keys + ["ARR"]].dropna()
            run = dep.merge(arr, on=keys).drop_duplicates()
            valid = (
                (run.ARR - run.DEP).between(
                    pd.Timedelta(seconds=1), pd.Timedelta(hours=1)
                )
                & run.DEP.dt.hour.between(6, 21)
                & run.ARR.dt.hour.between(6, 21)
            )
            journeys.append(run[valid])
        counts = pd.concat(journeys)
        days = counts.groupby(counts.DEP.dt.normalize()).size()
        results[route] = {
            period: {str(d.date()): int(days.get(d, 0)) for d in dates}
            for period, dates in windows().items()
        }
    return {"monthly_files": files, "completed_passenger_trips": results}


def window_steps(s, dates):
    start = s.time.dt.tz_localize("UTC").dt.tz_convert("Europe/Brussels")
    end = s.end_time.dt.tz_localize("UTC").dt.tz_convert("Europe/Brussels")
    keep = (
        start.dt.tz_localize(None).dt.normalize().isin(dates)
        & start.dt.hour.between(6, 21)
        & end.dt.hour.between(6, 21)
        & start.dt.date.eq(end.dt.date)
    )
    return s.loc[keep].reset_index(drop=True)


def draw_passages(track, coords, rows, indiv, rail):
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.ticker import MaxNLocator

    fig, panels = plt.subplots(
        2, 3, figsize=(11, 6.6), height_ratios=[2.1, 1], sharey="row"
    )
    center = np.array(track.centroid.coords[0])
    paths = (coords - center) / 1000
    outline = np.concatenate(
        [(np.asarray(part.coords) - center) / 1000 for part in be.parts(track)]
    )
    covered = (
        rows.bird.eq(indiv)
        & rows.cross
        & rows.day.isin(np.concatenate(list(windows().values())))
    )
    extent = np.vstack([outline, paths[covered.to_numpy()].reshape(-1, 2)])
    low, high = extent.min(axis=0) - 0.6, extent.max(axis=0) + 0.6
    colors = {"50A": "#923c2f", "51": "#78748a", "66": "#24735a"}
    for i, (phase, dates) in enumerate(windows().items()):
        ax, daily = panels[:, i]
        selection = rows.bird.eq(indiv) & rows.day.isin(dates) & rows.cross
        for part in be.parts(track):
            xy = (np.asarray(part.coords) - center) / 1000
            ax.plot(*xy.T, color="#253e4e", lw=2)
        for xy in paths[selection.to_numpy()]:
            ax.plot(*xy.T, color="#d3772b", ls="--", lw=1.0, alpha=0.85)
            ax.scatter(*xy.T, color="#a14917", s=11, zorder=3)
        ax.set_title(
            ["Before interruption", "During works", "After reopening"][i],
            weight="bold",
            loc="left",
        )
        ax.text(
            0.02,
            0.97,
            f"{selection.sum()} inferred crossings",
            transform=ax.transAxes,
            va="top",
            fontsize=9,
        )
        ax.set_aspect("equal", adjustable="box")
        ax.set_xlim(low[0], high[0])
        ax.set_ylim(low[1], high[1])
        ax.set_xlabel("East (km)")
        ax.yaxis.set_major_locator(MaxNLocator(4, integer=True))
        for label, by_date in rail.items():
            daily.plot(
                range(9),
                [by_date[phase][str(d.date())] for d in dates],
                marker="o",
                ms=3,
                lw=1.4,
                color=colors[label],
            )
        daily.set_ylim(-5, 115)
        daily.set_xticks([0, 4, 8], [d.strftime("%d %b") for d in dates[[0, 4, 8]]])
        for chart in [ax, daily]:
            chart.spines[["top", "right"]].set_visible(False)
            chart.grid(axis="y", color="#d9ddd9", lw=0.6)
            chart.set_axisbelow(True)
    panels[0, 0].set_ylabel("North (km)")
    panels[1, 0].set_ylabel("Passenger trips per day")
    fig.suptitle(
        "GPS-inferred railway crossings by one lesser black-backed gull",
        x=0.08,
        ha="left",
        fontsize=16,
        weight="bold",
    )
    fig.text(
        0.08,
        0.90,
        "Dots show GPS fixes. Dashed lines interpolate between fixes. Solid blue shows the sampled railway.",
        fontsize=10,
    )
    labels = {
        "50A": "Oostende (interrupted)",
        "51": "Blankenberge",
        "66": "Zedelgem (continuing)",
    }
    fig.legend(
        [Line2D([0], [0], color=colors[k], lw=2) for k in labels],
        list(labels.values()),
        loc="lower center",
        ncol=3,
        frameon=False,
    )
    fig.subplots_adjust(
        left=0.08, right=0.99, top=0.84, bottom=0.14, hspace=0.42, wspace=0.15
    )
    fig.savefig(be.DOCS / "oostende_gull_passages.png", dpi=190, bbox_inches="tight")
    plt.close(fig)


def proximity(fixes, axes, use_hdop, plot_rail=None):
    """Count directly observed positions separately from movements inferred between them."""
    df = fixes.copy()
    df["bird"] = df["individual-local-identifier"]
    df["time"] = pd.to_datetime(df.timestamp, format="mixed", utc=True).dt.tz_convert(
        "Europe/Brussels"
    )
    df = (
        df.drop_duplicates(["bird", "time", "location-long", "location-lat"])
        .sort_values(["bird", "time"])
        .reset_index(drop=True)
    )
    valid = (
        df.visible.eq(True)
        & df["sensor-type"].eq("gps")
        & ~df["import-marked-outlier"].eq(True)
        & ~df.duplicated(["bird", "time"], keep=False)
        & df["location-long"].between(2.55, 3.32)
        & df["location-lat"].between(50.96, 51.46)
        & df.time.dt.hour.between(6, 21)
    )
    if use_hdop:
        valid &= (
            df["gps:hdop"].gt(0)
            & df["gps:hdop"].le(5)
            & df["gps:satellite-count"].ge(4)
        )
    else:
        valid &= df["location-error-numerical"].between(0, 25) & ~df[
            "manually-marked-outlier"
        ].eq(True)
    df = (
        df.assign(source_order=df.index)
        .loc[
            valid,
            [
                "bird",
                "time",
                "tag-local-identifier",
                "source_order",
                "location-long",
                "location-lat",
            ],
        ]
        .dropna()
    )
    x, y = be.CRS.transform(
        df["location-long"].to_numpy(), df["location-lat"].to_numpy()
    )
    points = sh.points(x, y)
    days = df.time.dt.tz_localize(None).dt.normalize()
    nxt = df.shift(-1)
    dt = (nxt.time - df.time).dt.total_seconds()
    endx, endy = np.roll(x, -1), np.roll(y, -1)
    travel = np.hypot(endx - x, endy - y)
    successive = (
        df.bird.eq(nxt.bird)
        & df["tag-local-identifier"].eq(nxt["tag-local-identifier"])
        & nxt.source_order.eq(df.source_order + 1)
        & days.eq(days.shift(-1))
        & dt.between(1, 1800)
        & (travel >= 50)
        & (travel <= 5000)
        & (travel / dt <= 45)
    )
    out = {}
    for route, parts in axes.items():
        line = sh.union_all(parts)
        distance = sh.distance(points, line)
        route_stats = {}
        for radius in (250, 5000):
            bird_sets = []
            stats = {}
            for phase, dates in windows().items():
                take = df[(distance <= radius) & days.isin(dates)]
                birds = set(take.bird)
                bird_sets.append(birds)
                stats[phase] = {
                    "fixes": len(take),
                    "birds": len(birds),
                    "bird_days": len(
                        take.assign(day=take.time.dt.date)[
                            ["bird", "day"]
                        ].drop_duplicates()
                    ),
                }
            stats["birds_in_all_three"] = len(set.intersection(*bird_sets))
            route_stats[str(radius)] = stats
        candidates = (
            successive.to_numpy(dtype=bool, na_value=False)
            & (distance <= 5000)
            & (np.roll(distance, -1) <= 5000)
        )
        broad = df.loc[candidates, ["bird", "time"]].copy()
        coordinates = np.stack(
            [
                np.column_stack([x[candidates], y[candidates]]),
                np.column_stack([endx[candidates], endy[candidates]]),
            ],
            axis=1,
        )
        broad["cross"] = sh.crosses(sh.linestrings(coordinates), line)
        broad["day"] = days[candidates]
        broad["minutes"] = dt[candidates] / 60
        broad["length_m"] = travel[candidates]
        stats = {}
        overlapping = []
        for phase, dates in windows().items():
            rows = broad[broad.day.isin(dates)]
            crossed = rows[rows.cross]
            overlapping.append(set(crossed.bird))
            stats[phase] = {
                "opportunities": len(rows),
                "birds": rows.bird.nunique(),
                "crossings": len(crossed),
                "crossing_birds": crossed.bird.nunique(),
                "crossing_bird_days": len(crossed[["bird", "day"]].drop_duplicates()),
                "median_crossing_minutes": float(crossed.minutes.median())
                if len(crossed)
                else None,
                "median_crossing_chord_m": float(crossed.length_m.median())
                if len(crossed)
                else None,
            }
        stats["crossing_birds_all_periods"] = len(set.intersection(*overlapping))
        if (
            plot_rail is not None
            and route == "50A"
            and stats["crossing_birds_all_periods"] == 1
        ):
            draw_passages(
                line,
                coordinates,
                broad,
                next(iter(set.intersection(*overlapping))),
                plot_rail,
            )
        route_stats["broad_passage"] = stats
        out[route] = route_stats
    return out


def summary(record):
    out = {}
    for key, v in record.groupby(["period", "route"], sort=False):
        period, route = key
        out.setdefault(period, {})[route] = {
            "birds": v.bird.nunique(),
            "opportunities": len(v),
            "mean": float(v.value.mean()),
        }
    return out


def paired(record):
    means = (
        record.groupby(["bird", "route", "period"])
        .value.mean()
        .unstack(["route", "period"])
    )
    birds = {}
    for route in ROUTES:
        for p, q in [("before", "works"), ("works", "after")]:
            ab = means.reindex(columns=[(route, p), (route, q)]).dropna()
            birds[f"{route}_{p}_to_{q}"] = {
                "birds": len(ab),
                "mean_change": float((ab.iloc[:, 1] - ab.iloc[:, 0]).mean())
                if len(ab)
                else None,
            }
    for control in ("51", "66"):
        for p, q in [("before", "works"), ("works", "after")]:
            ab = means.reindex(
                columns=[(r, t) for r in ("50A", control) for t in (p, q)]
            ).dropna()
            delta = (ab["50A", q] - ab["50A", p]) - (ab[control, q] - ab[control, p])
            birds[f"controlled_{control}_{p}_to_{q}"] = {
                "birds": len(delta),
                "mean_change": float(delta.mean()) if len(delta) else None,
            }
    return birds


def summarize_flights(steps, axes):
    events = {"sustained": [], "alignment": [], "inferred_crossing": []}
    effort = {}
    for period, dates in windows().items():
        s = window_steps(steps, dates)
        effort[period] = {
            "regional_eligible_steps": len(s),
            "regional_birds": s.bird.nunique(),
        }
        t = triplets(s)
        for route, geo in axes.items():
            if not s.empty:
                b = be.bouts(s, geo)
                for metric, key in [
                    ("alignment", "alignment"),
                    ("crossing", "inferred_crossing"),
                ]:
                    events[key].append(
                        b.dropna(subset=[metric]).assign(
                            route=route, period=period, value=b[metric]
                        )
                    )
            if not t.empty:
                # encounters uses the same nearest-component and three-fix rules on each supplied axis.
                e = encounters(t, [{"rail": geo}], sides=["rail"])
                events["sustained"].append(
                    e.assign(route=route, period=period, value=lambda v: v.follow)
                )
    out = {}
    for m, frames in events.items():
        df = (
            pd.concat(frames, ignore_index=True)
            if frames
            else pd.DataFrame(columns=["bird", "period", "route", "value"])
        )
        out[m] = {"encounters": summary(df), "paired": paired(df)}
    return {"effort": effort, "metrics": out}


def main(gps, cache):
    axes = route_axes(gps)
    out = {
        "rail": actual_trips(cache),
        "lengths_km": {k: sum(x.length for x in g) / 1000 for k, g in axes.items()},
    }
    groups = {}
    deployments = {}
    receipts = {}
    out["direct_fixes_by_archive"] = {}
    for name, record in SOURCES.items():
        folder = cache if name == "DELTATRACK" else gps
        path = folder / f"{name}-gps-2021.csv.gz"
        meta = folder / (
            "deltatrack.json" if name == "DELTATRACK" else name + "-record.json"
        )
        j = json.loads(meta.read_bytes())
        native = next(f for f in j["files"] if f["key"] == path.name)
        if (
            int(j["id"]) != record
            or "md5:" + checksum(path, "md5") != native["checksum"]
        ):
            raise ValueError(f"Archive version mismatch for {name}")
        # Select the entire study window first, retaining every successive fix of each bird within it.
        cols = pd.read_csv(path, nrows=0).columns
        used = [
            c
            for c in cols
            if c
            in {
                "timestamp",
                "individual-local-identifier",
                "tag-local-identifier",
                "location-long",
                "location-lat",
                "visible",
                "location-error-numerical",
                "import-marked-outlier",
                "manually-marked-outlier",
                "sensor-type",
                "individual-taxon-canonical-name",
                "gps:hdop",
                "gps:satellite-count",
            }
        ]
        frames = []
        count = 0
        for part in pd.read_csv(path, usecols=used, chunksize=200000, low_memory=False):
            count += len(part)
            frames.append(
                part.loc[part.timestamp.str[:10].between("2021-10-15", "2021-11-22")]
            )
        period = pd.concat(frames, ignore_index=True)
        receipts[name] = {
            "zenodo": record,
            "md5": native["checksum"],
            "annual_rows": count,
            "window_pad_rows": len(period),
        }
        for sp, sub in period.groupby("individual-taxon-canonical-name"):
            if not sub["sensor-type"].eq("gps").any():
                continue
            deployments[name, sp] = set(
                sub["individual-local-identifier"].dropna().astype(str)
            )
            train_series = (
                out["rail"]["completed_passenger_trips"]
                if (name, sp) == ("DELTATRACK", "Larus fuscus")
                else None
            )
            out["direct_fixes_by_archive"].setdefault(name, {})[sp] = proximity(
                sub, axes, name == "DELTATRACK", train_series
            )
            steps, _ = be.steps_from_fixes(sub.copy(), use_hdop=(name == "DELTATRACK"))
            groups.setdefault(sp, []).append(steps)
    out["sources"] = receipts
    out["species"] = {}
    for sp, rows in groups.items():
        seen = set()
        for (name, species), ids in deployments.items():
            if species == sp:
                if seen.intersection(ids):
                    raise ValueError(
                        f"Reconcile cross-study individual IDs for {sp} in {name}"
                    )
                seen.update(ids)
        steps = (
            pd.concat(rows, ignore_index=True)
            .sort_values(["bird", "time"])
            .reset_index(drop=True)
        )
        out["species"][sp] = summarize_flights(steps, axes)
    (be.DOCS / "passenger_interruption_flights.json").write_text(
        json.dumps(out, indent=2, allow_nan=False), encoding="utf8"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("gps", type=Path)
    parser.add_argument("cache", type=Path)
    parser.add_argument(
        "--download",
        action="store_true",
        help="Fetch missing monthly train and Dutch GPS archives.",
    )
    args = parser.parse_args()
    if args.download:
        args.cache.mkdir(parents=True, exist_ok=True)
        for month in ("202110", "202111"):
            url = f"https://fr.ftp.opendatasoft.com/infrabel/PunctualityHistory/Data_raw_punctuality_{month}.csv"
            be.source_file(args.cache / f"{month}.csv", url, True)
        meta = args.cache / "deltatrack.json"
        be.source_file(meta, "https://zenodo.org/api/records/22102508", True)
        file = next(
            f
            for f in json.loads(meta.read_bytes())["files"]
            if f["key"] == "DELTATRACK-gps-2021.csv.gz"
        )
        be.source_file(args.cache / file["key"], file["links"]["self"], True)
    main(args.gps, args.cache)
