"""Render the route-level low-HWI estimates from the archived contrast tables."""
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt

root=Path(__file__).resolve().parent
first=json.loads((root/"first_12_months.json").read_bytes())
rows=[("ES","low","Cuenca–Utiel · iNaturalist"),("ES","eBird","Cuenca–Utiel · eBird"),
      ("SK","eBird","Sankō · eBird"),("JP","eBird","Yūbari · eBird")]
colors=["#136d76","#136d76","#53448c","#a74c32"]
fig,axes=plt.subplots(1,3,figsize=(10.1,3.5),sharex=True,sharey=True)
for i,(area,group,label) in enumerate(rows):
    a=first[area][group]
    r=json.loads((root/f"result_{area}_{group}.json").read_bytes())
    pairs=[(a["before_to_first12"]["jaccard"],(a["equal_record_jaccard"] or {}).get("change"))]
    for lag in ("early","late"):
        pairs.append((r["change_difference"]["pre_"+lag]["jaccard"],r["equal_record_jaccard"]["changes"][lag]))
    for ax,(raw,eq) in zip(axes,pairs):
        if raw is None:
            ax.text(0,3-i,"insufficient records",ha="center",va="center",fontsize=8,color="#656566",
                    bbox=dict(facecolor="white",edgecolor="none",pad=1))
            continue
        ax.plot([raw,eq],[3-i,3-i],c=colors[i],lw=1.3)
        ax.scatter(raw,3-i,facecolors="white",edgecolors=colors[i],s=55,zorder=3)
        ax.scatter(eq,3-i,color=colors[i],marker="D",s=28,zorder=4)
for ax,title in zip(axes,("First 12 months¹","Years +1 and +2²","Years +3 and +4²")):
    ax.axvline(0,color="#818181",lw=.8,zorder=0)
    ax.set_title(title,fontsize=11,loc="left",fontweight="bold")
    ax.set_xlim(-.255,.255)
    ax.set_xticks([-.2,0,.2])
    ax.set_ylim(-.65,3.65)
    ax.spines[["top","right","left"]].set_visible(False)
    ax.tick_params(axis="y",length=0)
axes[0].set_yticks(range(4),labels=[r[2] for r in reversed(rows)])
fig.supxlabel("Change in low-HWI community similarity relative to the active comparison (Jaccard)",fontsize=10,y=.215)
fig.text(.025,.11,"○  All eligible records       ◆  Equal numbers of detections in each observer half",fontsize=9)
fig.text(.025,.033,"¹ Relative to the preceding 12 months.   ² Relative to the two complete calendar years before cessation.",fontsize=8)
fig.subplots_adjust(left=.245,right=.975,top=.89,bottom=.34,wspace=.19)
fig.savefig(root/"low_hwi_timing.png",dpi=200,facecolor="white")
