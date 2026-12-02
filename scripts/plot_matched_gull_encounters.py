"""Show paired herring-gull encounters and the complete individual-level comparison."""

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import shapely as sh

import analyze_belgian_rail_flights as be
import analyze_savannah_vulture_rail as us


def observed_leg(steps, lines):
    points = sh.points(steps.x, steps.y)
    lines = np.array(lines, dtype=object)
    idx, d = sh.STRtree(lines).query_nearest(
        points, max_distance=250, all_matches=False, return_distance=True
    )
    near = lines[idx[1]]
    loc = sh.line_locate_point(near, points[idx[0]])
    use = (d >= 25) & (loc >= 25) & (loc <= sh.length(near) - 25)
    z = steps.iloc[idx[0, use]].assign(part=idx[1, use], chainage=loc[use]).copy()
    row = (
        z.assign(deviation=(z.length - z.length.median()).abs())
        .sort_values(["deviation", "time"])
        .iloc[0]
    )
    line = lines[int(row.part)]
    p = line.interpolate(float(row.chainage))
    xy = np.array([[row.x - p.x, row.y - p.y], [row.u - p.x, row.v - p.y]])
    return xy, np.asarray(line.coords) - [p.x, p.y]


def build(work):
    axes, _ = be.axes(work)
    receipts = json.loads((be.DOCS / "tracked_gull_movements.json").read_bytes())[
        "gps_archives"
    ]
    bouts = []
    steps = []
    for year in be.YEARS:
        name = f"HG_OOSTENDE-gps-{year}.csv.gz"
        assert "md5:" + us.checksum(work / name, "md5") == receipts[name]["checksum"]
        z, n = be.steps(work / name)
        assert n == receipts[name]["rows"]
        steps.append(z)
        for axis, g in axes.items():
            bouts.append(be.bouts(z, g).assign(axis=axis))
    steps = pd.concat(steps, ignore_index=True)
    bouts = pd.concat(bouts, ignore_index=True)
    counts = (
        bouts.groupby(["bird", "quarter", "axis"])
        .size()
        .unstack()
        .reindex(columns=list(axes))
        .dropna()
    )
    # Choose by amount of coverage on the least-observed axis, without looking at flight direction.
    chosen = counts.min(axis=1).sort_index().idxmax()
    sample = steps[steps.bird.eq(chosen[0]) & steps.quarter.eq(chosen[1])]
    routes = ("active", "former")
    measurements = [observed_leg(sample, axes[r + "_rail"]) for r in routes]
    means = {}
    prior = json.loads((be.DOCS / "hwi_common_flights_be.json").read_bytes())[
        "species"
    ]["HG_OOSTENDE"]
    for metric in ("alignment", "crossing"):
        z = bouts.groupby(["bird", "quarter", "axis"])[metric].mean().unstack().dropna()
        by_bird = (
            pd.DataFrame(
                {
                    r: z[r + "_rail"] - (z[r + "_left"] + z[r + "_right"]) / 2
                    for r in routes
                }
            )
            .groupby(level="bird")
            .mean()
        )
        assert len(by_bird) == 7 and len(z) == 10 and chosen in z.index
        for r in routes:
            assert np.isclose(by_bird[r].mean(), prior[metric]["by_route"][r]["excess"])
        means[metric] = by_bird
    return measurements, means


def draw(measurements, means, target):
    plt.rcParams.update(
        {"font.size": 10, "axes.spines.top": False, "axes.spines.right": False}
    )
    fig, axes = plt.subplots(2, 2, figsize=(8.4, 7.3), layout="constrained")
    lim = 50 * np.ceil((max(np.abs(x).max() for x, _ in measurements) + 55) / 50)
    tracks = ("#15645c", "#93542d")
    for ax, (points, line), label, col in zip(
        axes[0], measurements, ("A   Active railway", "B   Former railway"), tracks
    ):
        ax.plot(line[:, 0], line[:, 1], color=col, linewidth=3, zorder=1)
        ax.plot(*points.T, "--", color="#151515", linewidth=1, zorder=2)
        ax.scatter(*points[0], s=52, edgecolor="#151515", facecolor="white", zorder=3)
        ax.scatter(*points[1], s=46, c="#151515", zorder=4)
        ax.set(
            xlim=(-lim, lim),
            ylim=(-lim, lim),
            aspect="equal",
            xlabel="East (m)",
            ylabel="North (m)",
        )
        ax.set_title(label, loc="left", weight="bold")
        ax.grid(color="#dadada", alpha=0.5)
    for ax, (k, title, ylab, factor) in zip(
        axes[1],
        [
            ("alignment", "C   Flight alignment", "Rail minus references (index)", 1),
            (
                "crossing",
                "D   Inferred crossings",
                "Rail minus references (percentage points)",
                100,
            ),
        ],
    ):
        values = means[k].to_numpy() * factor
        for y in values:
            ax.plot([0, 1], y, "o-", color="#939caa", alpha=0.8, lw=1, ms=4)
        ax.axhline(0, color="#43474e", linestyle=":", lw=1)
        ax.plot([0, 1], values.mean(axis=0), "D-", color="#142d46", lw=2.6, ms=6)
        ax.set(
            xticks=[0, 1],
            xticklabels=["Active", "Former"],
            xlim=(-0.17, 1.17),
            ylabel=ylab,
        )
        ax.set_title(title, loc="left", weight="bold")
    fig.savefig(target, dpi=210)
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work", type=Path)
    args = p.parse_args()
    draw(*build(args.work), be.DOCS / "hwi_gull_paired_flights.png")
