from pathlib import Path
import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
ROOT=Path(__file__).resolve().parent
rows=list(csv.DictReader((ROOT/"results/audit.csv").open()))
primary=[x for x in rows if x["primary"]=="1"]
names=[x["plant"] for x in primary]
plt.rcParams.update({"svg.hashsalt":"meristem-context-026","font.family":"DejaVu Sans","font.size":10,"axes.spines.top":False,"axes.spines.right":False})
fig,axs=plt.subplots(1,2,figsize=(11.5,5),layout="constrained")
y=np.arange(len(names))
a=[float(x["source_r"]) for x in primary];b=[float(x["cropped_r"]) for x in primary]
for i in y:axs[0].plot([a[i],b[i]],[i,i],c="#b1b5bd",lw=2,zorder=1)
axs[0].scatter(a,y,c="#426784",label="Archived degrees",zorder=2)
axs[0].scatter(b,y,c="#a34271",label="Crop-induced degrees",zorder=2)
axs[0].axvline(0,c="#777",ls="--",lw=1)
axs[0].set_yticks(y,names);axs[0].invert_yaxis();axs[0].legend(loc="upper center",bbox_to_anchor=(.5,-.13),ncol=2,fontsize=8,frameon=False)
axs[0].set(title="Primary: one first frame per plant",xlabel="Pearson r on the same retained edges")
for i,p in enumerate(names):
 d=np.array([float(x["delta"]) for x in rows if x["plant"]==p])
 axs[1].scatter(d, np.full(len(d),i), s=19,alpha=.7,c=np.where(d<0,"#c36f3b","#426784"))
axs[1].axvline(0,c="#777",ls="--",lw=1);axs[1].set_yticks(y,names);axs[1].invert_yaxis()
axs[1].set(title="Sensitivity: 30 repeated settings per plant",xlabel="Crop-induced r − archived-context r")
fig.suptitle("Archived Arabidopsis shoot apical meristem contact networks",fontsize=14,fontweight="bold")
fig.savefig(ROOT/"figures/meristem-context.svg",metadata={"Date":None})
