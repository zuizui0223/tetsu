"""Map the observed forest and rail station pairs in the same Victorian grid and survey week."""

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np
import rasterio
from rasterio.windows import from_bounds, bounds as window_bounds
from pyproj import Transformer
from shapely.geometry import shape, box
from shapely.ops import transform

DOC = Path(__file__).resolve().parents[1] / "docs" / "railway_edges"


def main():
    work = Path("../forest_edge_hwi")
    data = json.loads(
        (DOC / "nonrail_forest_edge_panel_observations.json").read_bytes()
    )["au"]["rows"]
    study = [r for r in data if r["cell"] == [157, 15] and r["year"] == 2022]
    assert {r["status"] for r in study} == {"forest_edge", "active"}
    proj = Transformer.from_crs(4326, 32755, always_xy=True)

    def xy(points):
        return np.array(proj.transform(*np.array(points).T)).T

    total = np.concatenate(
        [
            xy(g[k])
            for r in study
            for g in r["geometry"].values()
            for k in g
            if k in {"xy", "edge_lonlat"}
        ]
    )
    low = total.min(axis=0) - 450
    high = total.max(axis=0) + 450
    frame = box(*low, *high)
    with rasterio.open(work / "tiles/55H_2022.tif") as ds:
        window = (
            from_bounds(*frame.bounds, transform=ds.transform)
            .round_offsets()
            .round_lengths()
        )
        a = ds.read(1, window=window)
        x, y, X, Y = window_bounds(window, ds.transform)
    ix = np.select(
        [a == 2, np.isin(a, [8, 11]), a == 5, a == 7], [1, 2, 3, 4], default=0
    )
    plt.rcParams.update(
        {
            "font.family": ["Yu Gothic", "DejaVu Sans"],
            "axes.unicode_minus": False,
            "font.size": 10,
        }
    )
    fig, (ax, offset) = plt.subplots(
        1,
        2,
        figsize=(11, 5.6),
        gridspec_kw={"width_ratios": [1.7, 1]},
        layout="constrained",
    )
    palette = ["#e9ebeb", "#92bda6", "#f2edd6", "#e4cfa9", "#d4cfd2"]
    ax.imshow(
        ix,
        cmap=ListedColormap(palette),
        vmin=0,
        vmax=4,
        extent=[x, X, y, Y],
        interpolation="nearest",
    )
    for f in json.loads((work / "Victoria_2022_state_rail.json").read_bytes())[
        "features"
    ]:
        rail = transform(proj.transform, shape(f["geometry"])).intersection(frame)
        for g in getattr(rail, "geoms", [rail]):
            if g.geom_type == "LineString" and not g.is_empty:
                c = np.array(g.coords)
                ax.plot(*c.T, color="#47515e", lw=1.5, zorder=2)
    colors = {"active": "#96461c", "forest_edge": "#005c64"}
    names = {"active": "現役線", "forest_edge": "非鉄道林縁"}
    marks = {"along": "o", "across": "^"}
    for r in study:
        arm = r["status"]
        col = colors[arm]
        for direction, g in r["geometry"].items():
            pos = xy(g["xy"])
            if "edge_lonlat" in g:
                ax.plot(*xy(g["edge_lonlat"]).T, color="#106743", lw=2, zorder=3)
            ax.plot(
                *pos.T,
                color=col,
                lw=1.6,
                ls="-" if direction == "along" else "--",
                zorder=4,
            )
            ax.scatter(
                *pos.T,
                c=col,
                s=50,
                marker=marks[direction],
                edgecolors="white",
                linewidth=0.9,
                zorder=5,
            )
    ax.set(
        xlim=(low[0], high[0]),
        ylim=(low[1], high[1]),
        aspect="equal",
        xticks=[],
        yticks=[],
    )
    ax.set_title("同じ週に調べた8地点", loc="left", fontweight="bold")
    base = low + [180, 160]
    ax.plot([base[0], base[0] + 1000], [base[1], base[1]], color="#263139", lw=3)
    ax.text(base[0] + 500, base[1] + 75, "1 km", ha="center", fontsize=9)
    ax.annotate(
        "N",
        xy=(0.94, 0.94),
        xytext=(0.94, 0.83),
        xycoords="axes fraction",
        ha="center",
        arrowprops=dict(arrowstyle="->", color="#263139"),
    )
    keys = [
        Patch(fc=palette[1], label="樹木被覆"),
        Line2D([], [], color="#106743", lw=2, label="抽出した林縁"),
        Line2D([], [], color="#47515e", label="州鉄道図の線形"),
        Line2D([], [], color="#334", marker="o", label="沿う方向"),
        Line2D([], [], color="#334", marker="^", ls="--", label="横切る方向"),
    ]
    ax.legend(
        handles=keys,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.01),
        ncol=3,
        frameon=False,
        fontsize=8,
    )
    for s in ax.spines.values():
        s.set_visible(False)
    offset.set_title("調査地点から縁・線路まで", loc="left", fontweight="bold")
    for i, r in enumerate(study):
        for k, g in r["geometry"].items():
            vals = g["offset_m"]
            ypos = (1 - i) + (0.10 if k == "along" else -0.10)
            offset.scatter(
                vals,
                [ypos] * len(vals),
                s=52,
                marker=marks[k],
                color=colors[r["status"]],
                edgecolors="white",
                zorder=3,
            )
        allvals = [z for g in r["geometry"].values() for z in g["offset_m"]]
        offset.text(
            min(allvals),
            1 - i + 0.22,
            f"{min(allvals):.0f}–{max(allvals):.0f} m",
            color=colors[r["status"]],
            fontsize=10,
        )
    offset.set(
        yticks=[1, 0],
        yticklabels=[names[r["status"]] for r in study],
        xlabel="最短距離（m）",
        xlim=(-35, 960),
        ylim=(-0.45, 1.56),
    )
    offset.grid(axis="x", color="#d9dede", lw=0.6)
    offset.spines[["top", "left", "right"]].set_visible(False)
    offset.tick_params(axis="y", length=0)
    fig.suptitle(
        "ビクトリア州の非鉄道林縁と現役線　｜　2022年9月14–20日",
        fontsize=15,
        fontweight="bold",
    )
    fig.savefig(DOC / "nonrail_forest_edge_victoria.png", dpi=200, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
