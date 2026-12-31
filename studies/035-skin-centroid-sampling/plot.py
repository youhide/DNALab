import argparse,json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
ROOT=Path(__file__).resolve().parent
p=argparse.ArgumentParser();p.add_argument("--output",type=Path,default=ROOT/"figures"/"sampling-audit.svg");args=p.parse_args()
plt.rcParams.update({"svg.hashsalt":"dnalab035","font.size":10,"font.family":"DejaVu Sans"})
rows=json.loads((ROOT/"results.json").read_text())["rows"]
fig,axes=plt.subplots(1,3,figsize=(13.5,6),sharey=True,gridspec_kw={"width_ratios":[1,1,1]})
colors=["#64748b","#0f766e","#a16207"]
for ax,(cohort,transform) in zip(axes,[("GSE74387","RMA"),("GSE113081","logCPM"),("GSE113081","median ratio")],strict=True):
    rr=[r for r in rows if (r["cohort"],r["transform"])==(cohort,transform)]
    for i,r in enumerate(rr):
        delta=r["delta"]; o=r["omissions"]["adjusted_ms"]
        for offset,key,color in zip([-.18,0,.18],["specimen_ms","centroid_ms","adjusted_ms"],colors):
            ax.scatter(delta[key],i+offset,s=38,c=color,zorder=3)
        ax.hlines(i+.18,o["min"],o["max"],color=colors[2],lw=1.4,zorder=2)
        ax.text(.02,i+.42,f'{o["negative"]}/{r["omission_count"]} negative',transform=ax.get_yaxis_transform(),fontsize=8,color="#475569",va="center")
    ax.axvline(0,color="#991b1b",ls="--",lw=1)
    ax.set_title(f"{cohort}\n{transform}",fontweight="bold")
    ax.set_xlabel("Day 14 − day 7 (squared scale)")
    ax.grid(axis="x",alpha=.2)
    ax.set_yticks(range(4),["All · Acomys","All · Mus","High · Acomys","High · Mus"])
    ax.set_ylim(3.65,-.65)
fig.suptitle("Skin recovery: observed centroid change and sampling sensitivity",fontsize=16,fontweight="bold")
handles=[plt.Line2D([0],[0],marker="o",linestyle="",color=color,label=label) for color,label in zip(colors,["Mean specimen distance²","Centroid distance²","Dispersion-adjusted centroid (range: triple omissions)"])]
fig.legend(handles=handles,loc="lower center",ncol=3,bbox_to_anchor=(.5,.07),frameon=False,fontsize=9)
fig.text(.5,.036,"Negative = closer to own day-zero reference. Ranges are deterministic sensitivity checks, not confidence intervals. Scales differ by platform.",ha="center",fontsize=9)
fig.subplots_adjust(left=.135,right=.985,top=.83,bottom=.20,wspace=.16)
fig.savefig(args.output,metadata={"Date":None})
