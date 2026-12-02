"""Plot annual low-HWI community overlap; independent lines are the units of comparison."""
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE=Path(__file__).resolve().parent
def main():
    data=json.loads((HERE/"communities.json").read_bytes())["areas"]
    cols=["#006B60","#AE6015","#475A78"]
    plots=[
        ("South Africa · bird atlas",["ZA_knysna","ZA_barkly","ZA_bellville"],
         ["George–Knysna","Aliwal North–Barkly East","Bellville–Wellington"],[2018,2021,2022,2025]),
        ("New Zealand · eBird",["NZ_stratford","NZ_otago","NZ_north"],
         ["Stratford–Okahukura","Otago Central","Main North Line"],[2021,2022,2025])]
    fig,axes=plt.subplots(1,2,figsize=(10,4.5),sharey=True)
    for ax,(title,routes,names,years) in zip(axes,plots):
        for color,r,name in zip(cols,routes,names):
            scores=[data[r]["birds"].get(str(y),{}).get("jaccard") for y in years]
            ax.plot(years,[float("nan") if s is None else s for s in scores],color=color,lw=1.6,marker="o",ms=5,label=name)
        ax.set_title(title,loc="left",fontweight="bold",fontsize=12)
        ax.set_xticks(years);ax.set_xlim(years[0]-.5,2025.5);ax.set_ylim(0,1)
        ax.spines[["top","right"]].set_visible(False);ax.grid(axis="y",alpha=.18)
        ax.legend(frameon=False,loc="lower left",fontsize=9);ax.set_xlabel("Observation year")
    axes[0].set_ylabel("Shared low-HWI species (Jaccard)")
    fig.subplots_adjust(left=.085,right=.98,bottom=.18,top=.87,wspace=.15)
    fig.savefig(HERE/"low_hwi_by_route.png",dpi=190,facecolor="white")

if __name__=="__main__":main()
