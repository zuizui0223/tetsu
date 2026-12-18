"""Draw a conceptual graphical abstract for Landscape Ecology; no outcome values."""
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.patches import FancyArrowPatch, Polygon, Rectangle
import numpy as np

DOCS = Path(__file__).resolve().parents[1]/"docs"/"railway_edges"
fig = plt.figure(figsize=(9,3.6),facecolor="white")
ax = fig.add_axes([0,0,1,1])
ax.set(xlim=(0,10),ylim=(0,4),aspect="equal")
ax.axis("off")
ink, rail, green = "#213f42", "#674b37", "#447e69"
fig.text(.045,.87,"What explains bird species sharing across railway landscapes?",
         fontsize=14.4,fontweight="semibold",color=ink)
centers = [(0.50,.96),(2.40,.96)]
for i,(x,y) in enumerate(centers):
    w=1.9
    ax.add_patch(Rectangle((x,y),w,w,color="#f3e8c5"))
    def patch(points, color):
        vertices = [(x+w*a,y+w*b) for a,b in points]
        ax.add_patch(Polygon(vertices,closed=True,facecolor=color,edgecolor="none"))
    patch([(0,.64+i*.06),(.26,.60),(.48,.72),(.66,.70),(.83,.81),(1,.72),(1,1),(0,1)],"#a6c7a7")
    patch([(0,.01),(.18,.13),(.36,.09),(.49,.26+i*.11),(.76,.31),(1,.19),(1,0)],"#cedec3")
    patch([(.04,.45),(.17,.53),(.30,.47),(.26,.37),(.12,.35)],"#d1b982")
    ax.add_patch(Rectangle((x,y),w,w,fill=False,edgecolor="#83918a",lw=1))
pts=np.array([[.50,1.32],[1.02,1.50],[1.58,1.72],[2.02,1.72],[2.4,1.83],[3.05,2.06],[3.5,2.24],[4.30,2.24]])
ax.plot(*pts.T,color=rail,lw=2)
ties=[]
for a,b in zip(pts,pts[1:]):
    v=b-a
    n=np.array([-v[1],v[0]])/np.linalg.norm(v)*.045
    for t0 in np.linspace(.1,.9,max(2,round(np.linalg.norm(v)/.15))):
        m=a+t0*v; ties.append([m-n,m+n])
ax.add_collection(LineCollection(ties,colors=rail,linewidths=1))
ax.annotate("",(.5,.77),(2.4,.77),arrowprops={"arrowstyle":"|-|","color":ink,"lw":.8})
ax.text(1.45,.56,"200 km",ha="center",fontsize=9,color=ink)
ax.text(2.40,.17,"Adjacent landscapes",ha="center",fontsize=10.3,fontweight="semibold",color=ink)
ax.text(5.02,2.60,"Connected rail length",fontsize=12,color=rail,fontweight="semibold")
ax.text(5.02,2.21,"How far does the mapped network extend\non each side of the boundary?",
        fontsize=10,color=ink,linespacing=1.3,va="top")
ax.text(5.02,1.23,"Plant assemblage similarity",fontsize=12,color=green,fontweight="semibold")
ax.text(5.02,.84,"How many plant species do the two\nlandscapes share?",
        fontsize=10,color=ink,linespacing=1.3,va="top")
for start,end,col in [((4.28,2.24),(4.90,2.63),rail),((4.27,1.22),(4.90,1.25),green)]:
    ax.add_patch(FancyArrowPatch(start,end,arrowstyle="-|>",mutation_scale=11,lw=1,color=col))
fig.savefig(DOCS/"railway_graphical_abstract.pdf",facecolor="white")
fig.savefig(DOCS/"railway_graphical_abstract.png",dpi=200,facecolor="white")
