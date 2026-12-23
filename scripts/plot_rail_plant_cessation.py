"""Plot published plot records and calendar-window inventories in their own units."""
import json
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter

DOCS = Path(__file__).resolve().parents[1]/"docs"/"railway_edges"
field = json.loads((DOCS/"poland_woody_recovery.json").read_bytes())["age_by_table_year"]
spain = json.loads((DOCS/"timed_cessation"/"full_calendar_flora.json").read_bytes())["ES"]
fig, (a,b) = plt.subplots(1,2,figsize=(9.1,3.7),layout="constrained")
green,blue = "#28745c","#386185"
a.set_title("A   Mature trees or shrubs on the track",loc="left",fontsize=11,fontweight="bold")
for i,key in enumerate(("active","under10","over10")):
    n,den=field[key]["mature"],field[key]["sites"]
    a.vlines(i,0,n/den,color=green,lw=3)
    a.scatter(i,n/den,s=65,color=green,zorder=3)
    a.annotate(f"{n}/{den}",(i,n/den),xytext=(0,8),textcoords="offset points",ha="center")
a.yaxis.set_major_formatter(PercentFormatter(1,decimals=0))
a.set(xticks=[0,1,2],xticklabels=["Active","<10 years",">10 years"],xlim=(-.48,2.48),ylim=(-.025,.9),
      ylabel="Surveyed plots with mature woody plants",xlabel="Railway status in NE Poland (120 m² per plot)")
b.set_title("B   Stature of recorded nonwoody species",loc="left",fontsize=11,fontweight="bold")
for role,label,color,marker in (("stop","Service interrupted",green,"o"),("live","Active reference",blue,"s")):
    values=[spain[role][p]["traits"]["scaled_height_nonwoody"]["mean"] for p in ("pre","early","late")]
    b.plot(range(3),values,color=color,marker=marker,ls="-" if role=="stop" else "--",label=label)
b.set(xticks=[0,1,2],xticklabels=["Before","1–2 years","3–4 years"],xlim=(-.2,2.2),ylim=(-.714,-.59),
      ylabel="Species mean stature (standardized log scale)",xlabel="Time relative to service interruption in Spain")
b.legend(frameon=False,loc="upper right",fontsize=9)
for ax in (a,b):
    ax.spines[["top","right"]].set_visible(False)
    ax.grid(axis="y",alpha=.2)
    ax.tick_params(axis="x",length=0,pad=7)
fig.savefig(DOCS/"plant_cessation.png",dpi=200)
