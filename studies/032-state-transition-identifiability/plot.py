from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent
d=json.loads((ROOT/"results/summary.json").read_text())
plt.rcParams.update({"svg.hashsalt":"abstract-state-032","font.family":"DejaVu Sans","font.size":10,"axes.spines.top":False,"axes.spines.right":False})
fig,axs=plt.subplots(1,3,figsize=(11,4.7),layout="constrained")
s=np.array(d["snapshots"]);x=np.arange(3);bottom=np.zeros(3)
colors=["#4a8395","#c49958","#9c79b4"]
for i,col in enumerate(colors):
 axs[0].bar(x,s[:,i],bottom=bottom,label="State "+"ABC"[i],color=col);bottom+=s[:,i]
axs[0].set_xticks(x,["t0","t1","t2"]);axs[0].set(title="Same observed snapshots",ylabel="Synthetic entities",ylim=(0,23));axs[0].legend(loc="upper center",bbox_to_anchor=(.5,-.12),fontsize=8,ncol=3,frameon=False)
for ax,key,title in [(axs[1],"min_example","4 of 20 labels differ"),(axs[2],"max_example","20 of 20 labels differ")]:
 matrix=np.array(d["steps"][0][key]).reshape(3,3)
 im=ax.imshow(matrix,vmin=0,vmax=8,cmap="Blues")
 for r in range(3):
  for c in range(3):ax.text(c,r,str(matrix[r,c]),ha="center",va="center",color="white" if matrix[r,c]>4 else "#222")
 ax.set_xticks(x,list("ABC"));ax.set_yticks(x,list("ABC"));ax.set(title=title,xlabel="Label at t1",ylabel="Label at t0")
fig.suptitle("Abstract reprogramming question: identical marginals, different histories",fontsize=14,fontweight="bold")
fig.savefig(ROOT/"figures/state-identifiability.svg",metadata={"Date":None})
