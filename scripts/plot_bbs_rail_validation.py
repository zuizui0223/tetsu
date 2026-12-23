"""Plot the prespecified independent-survey comparisons for the manuscript."""
import json
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator

DOCS = Path(__file__).resolve().parents[1] / "docs" / "railway_edges"
data = json.loads((DOCS/"bbs_rail_validation.json").read_bytes())
fig, axes = plt.subplots(1, 2, figsize=(9.4,4.0))
colors = {"photo": "#9a481d", "bbs": "#176a79"}


def point(ax, y, record, group):
    x = record["estimate"]
    lo, hi = record["interval"]
    ax.errorbar(x,y,xerr=[[x-lo],[hi-x]],fmt="o" if group=="bbs" else "s",markersize=5,
                color=colors[group],capsize=3,linewidth=1.5)


main = data["primary"]["associations"]
for y, key in enumerate(["high","low","difference"]):
    for group, delta in (("photo",-0.12),("bbs",0.12)):
        point(axes[0],y+delta,main[f"{group}_{key}"][-1],group)
axes[0].set(yticks=[0,1,2],yticklabels=["High HWI","Low HWI","Low − high"],
            xlabel="Active minus inactive crossing coefficient",title="A   Railway contrast · 182 boundaries")
for group, key, target, delta in (("bbs","bbs_north_america","bbs_low",.12),
                                  ("photo","photo_same_bbs","photo_low",-.12)):
    slopes = data["comparison"][key]["association_per_iqr"][target]
    for i, obs in enumerate(slopes):
        point(axes[1],2-i+delta,obs,group)
axes[1].set(yticks=[0,1,2],yticklabels=["Inactive rail reach","Active rail reach","Plant similarity"],
            xlabel="Low-HWI similarity change per predictor IQR",title="B   Landscape associations · 89 boundaries")
for ax in axes:
    ax.axvline(0,color="#666666",linewidth=.9,zorder=0,linestyle="--")
    ax.xaxis.set_major_locator(MaxNLocator(5))
    ax.spines[["top","right","left"]].set_visible(False)
    ax.tick_params(axis="y",length=0,pad=7)
    ax.set_ylim(-.55,2.55)
    ax.title.set_fontsize(11)
    ax.title.set_fontweight("semibold")
handles = [Line2D([],[],marker=m,linestyle="none",color=colors[g],label=l) for m,g,l in
           [("s","photo","iNaturalist photographs"),("o","bbs","Breeding Bird Survey")]]
fig.legend(handles=handles,loc="lower center",ncol=2,frameon=False)
fig.subplots_adjust(wspace=.56,left=.10,right=.98,top=.88,bottom=.27)
fig.savefig(DOCS/"bbs_rail_validation.png",dpi=230,bbox_inches="tight",facecolor="white")
