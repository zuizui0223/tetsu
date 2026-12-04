"""Forest plot of the joint plant predictors and spatial prediction checks."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]/"docs"/"railway_edges"


def plot():
    data = json.loads((ROOT/"plant_bird_bridge_results.json").read_bytes())["panels"]["full"]
    colors = ("#14695C", "#915225")
    fig,axes = plt.subplots(1,2,figsize=(10,3.65))
    fig.subplots_adjust(left=.19,right=.98,wspace=.8,top=.76,bottom=.24)
    names = ("Plant species overlap","Mean stature similarity")
    for ax in axes:
        ax.set_yticks([1,0],names)
        ax.tick_params(axis="y",length=0,pad=7)
        ax.set_ylim(-.55,1.6)
        ax.axvline(0,color="#8F9698",linestyle="--",linewidth=1)
        ax.spines[["top","right","left"]].set_visible(False)
        ax.grid(axis="x",color="#E2E6E5",lw=.65)
        ax.set_axisbelow(True)
    def point(ax,row,idx,estimate,band,label):
        lo,hi = band
        ax.errorbar(estimate,row+(.13 if idx==0 else -.13),xerr=[[estimate-lo],[hi-estimate]],
                    fmt=("o","s")[idx],color=colors[idx],markersize=5,capsize=3,
                    label=label if row==1 else None)
    for row,k in [(1,"plant_jaccard"),(0,"height_similarity")]:
        for i,g in enumerate(("low","high")):
            effect = data["associations"]["models"]["both"][k][g]
            point(axes[0],row,i,effect["estimate"],effect["interval"],("Low HWI","High HWI")[i])
    for row,k in [(1,"flora_vs_base"),(0,"height_vs_base")]:
        for i,s in enumerate(("spatial","forward_2025")):
            effect = data["prediction"][s]["comparisons"][k]["low"]
            point(axes[1],row,i,effect["percent"],effect["range"],("Same year","Forward to 2025")[i])
    axes[0].set_title("A   Within-region association",loc="left",fontweight="bold",pad=14)
    axes[1].set_title("B   Low-HWI spatial prediction",loc="left",fontweight="bold",pad=14)
    axes[0].set_xlabel("Difference in bird Jaccard per predictor IQR")
    axes[1].set_xlabel("Reduction in held-out mean squared error (%)")
    axes[0].set_xlim(-.025,.12)
    axes[1].set_xlim(-8,8)
    for ax in axes:
        ax.legend(loc="upper center",bbox_to_anchor=(.48,-.30),frameon=False,ncol=2,fontsize=9)
    fig.savefig(ROOT/"plant_bird_bridge.png",dpi=200,bbox_inches="tight",pad_inches=.18)
    plt.close(fig)


if __name__=="__main__":
    plot()
