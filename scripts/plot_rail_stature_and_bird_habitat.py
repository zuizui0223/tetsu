"""Render the published coefficient contrasts without refitting any model.

Run with Python 3 and matplotlib from any directory. The three reference
outputs are archived in zuizui0223/tetsu GitHub Actions runs 46105819255
(iNaturalist plant stature), 46112587255 (sPlotOpen plant stature), and
46236145435 (iNaturalist bird habitat). Tuples are estimate, lower, upper.
"""
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter
from PIL import Image


OUTPUT = Path(__file__).resolve().parents[1] / "figures"
INAT, SPLOT = "#176888", "#AC5022"
INK, SOFT = "#1D2F35", "#45555B"

# Ordered active minus inactive rail, followed by active rail minus road.
PLANT_INAT = (
    (-0.016039761338691415, -0.026820135998950494, -0.005259386678432338),
    (-0.03533460605217702, -0.05568893782501269, -0.01498027427934134),
)
PLANT_SPLOT = (
    (-0.012719668949043646, -0.03105255818761013, 0.005613220289522838),
    (-0.018468626632213714, -0.044142009054910517, 0.007204755790483085),
)
BIRD_INAT = (
    (-0.02143372372736843, -0.049152348285691316, 0.006284900830954451),
    (-0.04595309948939086, -0.08114439463355541, -0.010761804345226313),
)


def interval_rows(ax, data, offset, color, marker):
    for y, (point, lower, upper) in zip([1, 0], data):
        ax.errorbar(point, y + offset, xerr=[[point - lower], [upper - point]],
                    marker=marker, markersize=5.8, markeredgewidth=1.1,
                    markerfacecolor="white" if marker == "s" else color,
                    ecolor=color, color=color, linestyle="none",
                    elinewidth=1.6, capsize=3, capthick=1.1, zorder=4)


def tick_label(value, _):
    return "0" if abs(value) < 1e-9 else f"{value:.02f}".replace("-", "−")


def main():
    mpl.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9,
                         "pdf.fonttype": 42, "axes.labelcolor": INK,
                         "xtick.color": SOFT, "ytick.color": INK})
    fig, axes = plt.subplots(1, 2, figsize=(7.6, 3.05))
    fig.subplots_adjust(left=0.213, right=0.977, top=0.77, bottom=0.305, wspace=0.30)
    setups = [
        ("A", "Nonwoody plant stature", "Mean standardized log height", (-.062, .021), [-.06, -.04, -.02, 0, .02]),
        ("B", "Bird habitat openness", "Mean habitat score (1 dense to 3 open)", (-.093, .033), [-.09, -.06, -.03, 0, .03]),
    ]
    for ax, (letter, title, unit, limits, ticks) in zip(axes, setups):
        ax.text(0, 1.22, f"{letter}   {title}", transform=ax.transAxes,
                fontsize=11, fontweight="bold", color=INK, ha="left")
        ax.text(0, 1.075, unit, transform=ax.transAxes, fontsize=8.5, color=SOFT, ha="left")
        ax.axvline(0, color="#65757A", linewidth=0.85, linestyle=(0, (3, 3)), zorder=1)
        ax.axhline(.5, color="#D7DFE1", linewidth=.65, zorder=0)
        ax.set_xlim(limits)
        ax.set_ylim(-.45, 1.45)
        ax.set_xticks(ticks)
        ax.xaxis.set_major_formatter(FuncFormatter(tick_label))
        ax.tick_params(axis="x", labelsize=8, length=3, width=.65)
        ax.set_yticks([1, 0], ["Active − inactive rail", "Active rail − road"])
        ax.tick_params(axis="y", length=0, pad=8)
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.spines["bottom"].set_color("#A5B0B4")
        ax.spines["bottom"].set_linewidth(.7)
    axes[1].tick_params(labelleft=False)
    interval_rows(axes[0], PLANT_INAT, .13, INAT, "o")
    interval_rows(axes[0], PLANT_SPLOT, -.13, SPLOT, "s")
    interval_rows(axes[1], BIRD_INAT, 0, INAT, "o")
    fig.text(.595, .166, "Difference in slopes per unit of ln(1 + length in km)",
             ha="center", color=INK, fontsize=9)
    handles = [
        Line2D([], [], color=INAT, marker="o", lw=1.5, markersize=5.2,
               label="iNaturalist, 2023–2024 (369 cells)"),
        Line2D([], [], color=SPLOT, marker="s", markerfacecolor="white", lw=1.5,
               markersize=5.2, label="sPlotOpen, 1990–2015 (179 cells)"),
    ]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(.53, .012),
               ncol=2, frameon=False, fontsize=8.5, handlelength=1.8, columnspacing=2.5)
    OUTPUT.mkdir(parents=True, exist_ok=True)
    for extension in ("png", "pdf"):
        fig.savefig(OUTPUT / f"rail_stature_and_bird_habitat.{extension}",
                    dpi=300, facecolor="white")
    plt.close(fig)
    png = OUTPUT / "rail_stature_and_bird_habitat.png"
    with Image.open(png) as bitmap:
        palette = bitmap.convert("RGB").quantize(colors=128)
    palette.save(png, optimize=True, dpi=(300, 300))


if __name__ == "__main__":
    main()
