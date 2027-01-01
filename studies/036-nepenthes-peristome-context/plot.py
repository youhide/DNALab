"""Original plots from aggregate reanalysis; no source figures/images copied."""
from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parent
plt.rcParams.update({"svg.hashsalt":"DNALab036", "font.family":"DejaVu Sans",
                     "axes.spines.top":False,"axes.spines.right":False})
r=json.loads((ROOT/"results.json").read_text())
a=r["literal"]["thickness"]["stage_summary"]
b=r["alternatives"]["reconstructed"]["stage_summary"]
labels=["Proto","Radial","Papillate","Sharks’\nteeth","Early\nelong.","Late\nelong.","Mature"]
x=np.arange(len(labels))
fig,ax=plt.subplots(1,2,figsize=(11,4.7),layout="constrained")
for series,label,color,shift in [(a,"Literal worksheet labels","#b14b41",-.045),(b,"Post-hoc reconstruction","#147d87",.045)]:
    means=[np.nan if v["mean"] is None else v["mean"] for v in series.values()]
    se=[np.nan if v["se"] is None else v["se"] for v in series.values()]
    ax[0].errorbar(x+shift,means,yerr=se,label=label,color=color,marker="o",capsize=3)
ax[0].set_xticks(x,labels,fontsize=9)
ax[0].set_ylabel("Recorded thickness (µm), mean ± row SE")
ax[0].set_title("A. The archived labels change the trajectory",loc="left",weight="bold")
ax[0].legend(frameon=False,fontsize=9,loc="upper left")
ax[0].annotate("26 → 14 rows",xy=(3,9.39),xytext=(3.9,5.5),
               arrowprops={"arrowstyle":"->","color":"#b14b41"},color="#72302a",fontsize=9)
ax[0].set_ylim(4,27)
q=r["row_pairs"]
f=[100*v["radial_longer_count"]/v["n"] for v in q.values()]
ax[1].bar(x,f,color=["#147d87" if z>=50 else "#c69142" for z in f],width=.7)
ax[1].axhline(50,color="#777",linestyle="--",linewidth=1)
ax[1].set_xticks(x,labels,fontsize=9)
ax[1].set_ylim(0,112)
ax[1].set_ylabel("Workbook length > width (% of rows)")
ax[1].set_title("B. Direction changes in planar dimensions",loc="left",weight="bold")
for i,(z,v) in enumerate(zip(f,q.values())):
    ax[1].text(i,z+2,f"{v['radial_longer_count']}/{v['n']}",ha="center",fontsize=9)
fig.suptitle("Nepenthes × hookeriana | workbook consistency audit",fontsize=15,weight="bold")
fig.supxlabel("Source: Lessware et al., doi:10.1093/aob/mcae147, Fig. 4 workbook. Row SE is descriptive, not a specimen-level interval.",fontsize=9)
(ROOT/"figures").mkdir(exist_ok=True)
fig.savefig(ROOT/"figures"/"peristome-context.svg",metadata={"Date":None})
plt.close(fig)
