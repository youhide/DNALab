from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent
d=json.loads((ROOT/"results/summary.json").read_text())
plt.rcParams.update({"svg.hashsalt":"skin-recovery-030","font.family":"DejaVu Sans","font.size":10,"axes.spines.top":False,"axes.spines.right":False})
fig,axs=plt.subplots(1,2,figsize=(11,4.9),layout="constrained")
for i,(species,color) in enumerate([("aco","#44798b"),("mus","#bd8752")]):
 r=next(r for r in d["results"] if r["species"]==species and r["method"]=="js")
 for j,k in enumerate(["baseline_loo","day7","day14"]):
  v=r[k];xx=j+(i-.5)*.23+np.linspace(-.045,.045,len(v))
  axs[0].scatter(xx,v,label=("Acomys" if i==0 else "Mus") if j==0 else None,color=color,s=45)
  axs[0].plot([j+(i-.5)*.23-.08,j+(i-.5)*.23+.08],[np.mean(v)]*2,c=color,lw=2)
 vals=[(r["day7_summary"]["mean"]-r["day14_summary"]["mean"])/r["day7_summary"]["mean"]*100 for r in d["results"] if r["species"]==species]
 x=np.arange(4)+(i-.5)*.34
 b=axs[1].bar(x,vals,width=.34,color=color)
 axs[1].bar_label(b,labels=[f"{q:.1f}%" for q in vals],fontsize=8)
axs[0].set_xticks(range(3),["Day 0 LOO","Day 7","Day 14"]);axs[0].set(title="Distance to own baseline; sample-level data",ylabel="Jensen–Shannon distance (base 2)")
axs[0].legend(frameon=False);axs[0].set_ylim(0,.4)
axs[1].set_xticks(range(4),["JS","Hellinger","log CPM","median ratio"],rotation=15)
axs[1].set(title="Relative reduction from day 7 to 14",ylabel="Reduction in mean distance (%)",ylim=(0,50))
fig.suptitle("Skin-wound transcript profiles in Acomys and Mus (GSE113081)",fontsize=14,fontweight="bold")
fig.savefig(ROOT/"figures/skin-recovery.svg",metadata={"Date":None})
