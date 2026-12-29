import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from fractions import Fraction as F
from analyze import cycle
ROOT=Path(__file__).resolve().parent
d=json.loads((ROOT/"results/summary.json").read_text())
plt.rcParams.update({"svg.hashsalt":"sarracenia-028","font.family":"DejaVu Sans","font.size":10,"axes.spines.top":False,"axes.spines.right":False})
fig=plt.figure(figsize=(12,6.2),layout="constrained")
gs=fig.add_gridspec(2,5,width_ratios=[1.4,1.4,1,1,1],height_ratios=[1,1])
ax=fig.add_subplot(gs[:,:2])
rows=d["published_comparisons"]; y=list(range(len(rows)))
for z,lab,col,mark in [("reported_p","Published p","#6489a0","o"),("bh_adjusted","BH adjusted","#925d91","s"),("bonferroni","Bonferroni","#af8449","^")]:
 ax.scatter([r[z] for r in rows],y,label=lab,color=col,marker=mark,s=48)
ax.set_xscale("log");ax.axvline(.05,color="#777",ls="--",lw=1)
ax.set_yticks(y,[r["layer"] for r in rows]);ax.invert_yaxis();ax.set(xlabel="p-value (log scale)",title="Published Sarracenia figure 3j\nCell-level comparisons; not plant-level inference")
ax.legend(loc="upper center",bbox_to_anchor=(.5,-.13),ncol=2,frameon=False,fontsize=8)
c=((F(0),F(0),F(1),F(1)),);a_mid,b_mid,end=cycle(c,"x")
for row,(mid,tag) in enumerate([(a_mid,"A: Division → growth"),(b_mid,"B: Growth → division")]):
 for col,cells in enumerate([c,mid,end]):
  p=fig.add_subplot(gs[row,col+2])
  for i,(x0,y0,x1,y1) in enumerate(cells):
   p.add_patch(Rectangle((x0,y0),x1-x0,y1-y0,facecolor=["#8db6be","#b6d7dd"][i%2],edgecolor="#35515c",linewidth=1.5))
  p.set_xlim(-.1,2.1);p.set_ylim(-.1,1.1);p.set_aspect("equal");p.axis("off")
  if row==0:p.set_title(["Start","Intermediate","Endpoint"][col],fontsize=10)
  if col==0:p.text(.5,-.14,tag,transform=p.transAxes,ha="center",fontsize=9,fontweight="bold")
  if col==1:p.text(.5,-.10,f"{len(cells)} cell(s)",transform=p.transAxes,ha="center",fontsize=9)
fig.suptitle("Sarracenia: observed contrast versus abstract causal-order ambiguity",fontweight="bold",fontsize=14)
fig.savefig(ROOT/"figures/morphogenesis-context.svg",metadata={"Date":None})
