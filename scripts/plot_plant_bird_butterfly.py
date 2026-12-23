"""Plot the species-overlap tests and the independent cross-track habitat comparison."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]/"docs"/"railway_edges"


def plot():
    bird = json.loads((ROOT/"plant_bird_butterfly_results.json").read_bytes())["butterfly"]["associations"]
    forest = json.loads((ROOT/"rail_forest_openings.json").read_bytes())["all"]["estimates"]
    fig, (left,right) = plt.subplots(1,2,figsize=(11.8,3.6))
    fig.subplots_adjust(left=.20,right=.98,top=.80,bottom=.23,wspace=.95)
    for ax in (left,right):
        ax.axvline(0,color="#9A9E9F",ls="--",lw=1)
        ax.spines[["top","left","right"]].set_visible(False)
        ax.tick_params(axis="y",length=0,pad=6)
        ax.grid(axis="x",color="#dce2e1",lw=.6)
        ax.set_axisbelow(True)
    def point(ax,y,mid,lo,hi,color,shape="o",label=None):
        ax.errorbar(mid,y,xerr=[[mid-lo],[hi-mid]],fmt=shape,color=color,
                    markersize=5,capsize=3,lw=1.4,label=label)
    for i,key in enumerate(("plant_to_butterfly","plant_to_bird","plant_given_butterfly","butterfly_given_plant")):
        e=bird[key]
        point(left,3-i,e["estimate"][0],e["lower"][0],e["upper"][0],"#166c61")
    left.set_yticks([3,2,1,0],["Plants – butterflies","Plants – birds",
                               "Plants – birds | butterflies","Butterflies – birds | plants"])
    left.set_ylim(-.5,3.5)
    left.set_title("A   Species sharing across 193 boundaries",loc="left",size=11)
    left.set_xlabel("Similarity difference per predictor IQR")
    for label,i,offset,color,shape in (("Mapped active","active_normal",.13,"#15546a","o"),
                                       ("Mapped inactive","inactive_normal",-.13,"#b16934","s")):
        e=forest[i+"_on_minus_off"]
        for j in range(3):
            point(right,2-j+offset,100*e["value"][j],100*e["lower"][j],100*e["upper"][j],
                  color,shape,label if j==0 else None)
    right.set_yticks([2,1,0],["All openings","Shrub / grass / bare","Crop / built dependent"])
    right.set_ylim(-.6,2.65)
    right.set_title("B   Forest openings at 838 rail sites",loc="left",size=11)
    right.set_xlabel("Rail minus local controls (percentage points)")
    right.legend(loc="lower right",bbox_to_anchor=(1,1.12),frameon=False,ncol=2,fontsize=8)
    fig.savefig(ROOT/"plant_bird_butterfly_forest.png",dpi=180,bbox_inches="tight",facecolor="white")
    plt.close(fig)


if __name__=="__main__":
    plot()
