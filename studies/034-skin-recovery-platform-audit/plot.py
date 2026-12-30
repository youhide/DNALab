"""Plot aggregate observed array distances, not a synthetic model."""
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT=Path(__file__).resolve().parent
j=json.loads((ROOT/"results.json").read_text())
plt.rcParams.update({"svg.hashsalt":"dnalab034","font.size":11,"axes.spines.top":False,"axes.spines.right":False})
colors={"Aco":"#177E89","Mus":"#CA6702"}
metrics=["RMS","MAE","Pearson distance","Spearman distance","Baseline scaled RMS"]
fig,axs=plt.subplots(1,3,figsize=(13.5,5.8),gridspec_kw={"width_ratios":[1,1,1.2]})
for ax,subset,title in zip(axs[:2],["all","baseline-high"],["All 41,345 array features","18,142 baseline-high features"]):
    for k,sp in enumerate(["Aco","Mus"]):
        rows=[r for r in j["rows"] if r["subset"]==subset and r["species"]==sp]
        ax.barh(np.arange(5)+(k-.5)*.32,[100*r["fractional_reduction"] for r in rows],
                .32,color=colors[sp],label="Acomys" if sp=="Aco" else "Mus")
    ax.set_yticks(np.arange(5),["RMS","Mean absolute","Pearson","Spearman","Baseline-scaled RMS"])
    ax.invert_yaxis();ax.set_xlim(0,25);ax.set_xlabel("Day 7 → 14 distance reduction (%)");ax.set_title(title,fontsize=11)
    ax.grid(axis="x",alpha=.2);ax.set_axisbelow(True)
axs[1].set_yticklabels([])
axs[0].legend(loc="lower right",frameon=False,fontsize=9)
ax=axs[2]
labels=[];cent=[];disp=[]
for r in j["decomposition"]:
    p=r["change"];t=-p["mean_square"]
    labels.append(("All" if r["subset"]=="all" else "Baseline-high")+"\n"+("Acomys" if r["species"]=="Aco" else "Mus"))
    cent.append(-p["centroid_square"]/t*100);disp.append(-p["dispersion"]/t*100)
ax.barh(np.arange(4),cent,color="#4C78A8",label="Centroid movement")
ax.barh(np.arange(4),disp,left=cent,color="#B9C9D6",label="Lower dispersion")
for i,(a,b) in enumerate(zip(cent,disp)):
    ax.text(a/2,i,f"{a:.0f}%",color="white",ha="center",va="center",fontsize=10)
    ax.text(a+b/2,i,f"{b:.0f}%",color="#263238",ha="center",va="center",fontsize=10)
ax.set_yticks(np.arange(4),labels);ax.invert_yaxis();ax.set_xlim(0,100)
ax.set_xlabel("Share of mean-square decrease (%)");ax.set_title("What accounts for the decrease?",fontsize=11)
ax.legend(loc="upper center",bbox_to_anchor=(.5,-.14),frameon=False,fontsize=9)
fig.suptitle("Skin repair: both species approach baseline, but the ranking depends on the metric",fontweight="bold",fontsize=15,y=.98)
fig.text(.5,.02,"GSE74387 · 33 deposited arrays · 5 Acomys and 6 Mus arrays per stage · descriptive, not biological replication or anatomy",ha="center",fontsize=10,color="#475569")
fig.subplots_adjust(left=.13,right=.98,top=.83,bottom=.23,wspace=.48)
fig.savefig(ROOT/"figures"/"skin-platform.svg",metadata={"Date":None})
plt.close(fig)
