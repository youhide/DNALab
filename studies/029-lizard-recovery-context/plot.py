from pathlib import Path
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent
d=json.loads((ROOT/"results/summary.json").read_text())["distances"]
plt.rcParams.update({"svg.hashsalt":"lizard-recovery-029","font.family":"DejaVu Sans","font.size":10,"axes.spines.top":False,"axes.spines.right":False})
fig,axs=plt.subplots(1,2,figsize=(11,4.7),layout="constrained",sharey=True)
for ax,contrast,title in zip(axs,["regrown_vs_original","regrown_vs_day0"],["Same-date original portion","Separate day-zero baseline"]):
 for m,label,col,ls in [("summed","Summed counts","#44798b","-"),("equal_barcode","Equal barcode","#b46747","-"),("strict_summed","Filtered, summed","#44798b","--"),("strict_equal_barcode","Filtered, equal barcode","#b46747","--")]:
  rr=[r for r in d if r["method"]==m and r["contrast"]==contrast]
  ax.plot([r["day"] for r in rr],[r["js"] for r in rr],label=label,color=col,ls=ls,marker="o")
 ax.set_xticks([14,21,28]);ax.set(title=title,xlabel="Days after tail loss",ylim=(0,.66))
axs[0].set_ylabel("Jensen–Shannon distance (base 2)")
axs[1].legend(loc="upper right",fontsize=8,frameon=False)
fig.suptitle("Anolis carolinensis: reference- and weighting-dependent similarities",fontsize=14,fontweight="bold")
fig.savefig(ROOT/"figures/recovery-context.svg",metadata={"Date":None})
