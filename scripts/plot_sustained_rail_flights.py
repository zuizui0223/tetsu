"""Show measured fixes in rail-relative metres and individual-weighted contrasts."""
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

DOCS = Path(__file__).resolve().parents[1]/"docs"/"railway_edges"
data = json.loads((DOCS/"sustained_flights_us.json").read_bytes())
fig, axes = plt.subplots(1,3,figsize=(11.4,3.55),layout="constrained",
                         gridspec_kw={"width_ratios":[1,1,1.2]})
paths = data["Coragyps atratus"]["illustrated_paths"]
for ax,key,title in zip(axes[:2],("single_side","broader_rule_only"),
                        ("A   Along one side","B   Across the track")):
    row = paths[key]
    rail,fixes = (np.array(row[n]) for n in ("rail_relative_m","fixes_relative_m"))
    ax.plot(*rail.T,color="#596670",lw=2,label="Mapped railway")
    ax.plot(*fixes.T,ls="--",color="#17745f",marker="o",lw=1.5,ms=5,label="Three GPS fixes")
    for i,(x,y) in enumerate(fixes):
        ax.annotate(str(i+1),(x,y),xytext=(0,7),textcoords="offset points",ha="center",fontsize=8)
    ax.set(xlabel="Along initial railway direction (m)",xlim=(-80,705),ylim=(-205,210),aspect="equal")
    ax.set_title(title,loc="left",fontweight="bold",fontsize=10)
axes[0].set_ylabel("Cross-track direction (m)")
axes[0].legend(loc="upper left",frameon=False,fontsize=7)
ax=axes[2]
for i,(name,metric,label) in enumerate([
        ("Coragyps atratus","mapped","Black vulture · near line"),
        ("Coragyps atratus","single_side","Black vulture · one side"),
        ("Cathartes aura","mapped","Turkey vulture · near line"),
        ("Cathartes aura","single_side","Turkey vulture · one side")]):
    v=data[name][metric]
    point=100*v["difference"]
    lo,hi=100*np.array(v["bird_bootstrap95"])
    ax.plot([lo,hi],[i,i],lw=2,color="#546974")
    ax.scatter(point,i,s=28,color="#17745f",zorder=3)
    ax.annotate(label,(-2.3,i),xytext=(0,6),textcoords="offset points",fontsize=8)
ax.axvline(0,color="#888888",lw=.9,ls="--",zorder=0)
ax.set(yticks=[],xlim=(-2.5,15),ylim=(3.55,-.75),xlabel="Rail minus paired references (pp)")
ax.set_title("C   Difference in frequency",loc="left",fontweight="bold",fontsize=10)
for ax in axes:
    ax.spines[["right","top"]].set_visible(False)
fig.savefig(DOCS/"sustained_flights.png",dpi=200)
