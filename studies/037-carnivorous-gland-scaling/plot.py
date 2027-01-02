"""Plot inferred constant-factor intervals relative to declared mean counts."""
from pathlib import Path
import json
import os

os.environ.setdefault("MPLCONFIGDIR", "/tmp/dnalab037-mpl")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FixedFormatter

HERE=Path(__file__).resolve().parent
data=json.loads((HERE/"results.json").read_text())
rows=data["columns"]
labels=["Drosophyllum · sessile","Drosophyllum · stalked","D. capensis · stalked",
        "D. roseana · stalked","Dionaea · sessile","Nepenthes × ventrata · sessile"]
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10,"svg.fonttype":"none","svg.hashsalt":"study037"})
fig,axs=plt.subplots(1,2,figsize=(10.8,5.6),sharey=True)
fig.subplots_adjust(left=.26,right=.97,wspace=.16,top=.73,bottom=.24)
for k,(stage,title) in enumerate([("cell_to_gland","Cells / gland"),("gland_to_zone","Glands / digestive zone")]):
    ax=axs[k]
    for i,r in enumerate(rows):
        n=r["declared_count_means"][k]
        lo,hi=[x/n for x in r["combined_intervals"][stage]]
        color="#c04436" if i<2 else "#24778b"
        mid=(lo+hi)/2
        ax.errorbar(mid,i,xerr=[[mid-lo],[hi-mid]],fmt="o",color=color,capsize=4,ms=6,zorder=4)
        if i<2:
            alt=rows[1-i]["declared_count_means"][k]/n
            ax.scatter(alt,i,marker="D",s=49,facecolor="none",edgecolor="#302c6d",linewidth=1.4,zorder=5)
            ax.plot([1,mid],[i,i],linestyle=":",color=color,alpha=.6)
    ax.axvline(1,color="#263238",linewidth=1.2,linestyle="--")
    ax.set_xscale("log",base=2)
    ax.set_xlim(.2,5)
    ax.xaxis.set_major_locator(FixedLocator([.25,.5,1,2,4]))
    ax.xaxis.set_major_formatter(FixedFormatter(["¼","½","1","2","4"]))
    ax.grid(axis="x",alpha=.16)
    ax.set_title(title,weight="bold",pad=13)
    ax.set_xlabel("Implied factor ÷ printed anatomical count")
    for spine in ("top","right","left"):ax.spines[spine].set_visible(False)
axs[0].set_yticks(range(len(labels)),labels)
axs[0].invert_yaxis()
fig.suptitle("Two gland columns show crossed scaling factors",x=.03,ha="left",fontsize=19,weight="bold")
fig.text(.03,.825,"Table 2 factor intervals from the published volume and marker summaries (means + SD);\nnormalized to each same-column Table 1 count. Diamond = opposite gland type count.",fontsize=10.5)
fig.text(.03,.055,"Dashed line: same-column anatomical count. Intervals reflect displayed rounding, not biological uncertainty.\nSource: Ivesic et al. (2023), Plants 12:341, DOI 10.3390/plants12020341, Tables 1–2. Reanalysis.",fontsize=9,color="#445")
(HERE/"figures").mkdir(exist_ok=True)
fig.savefig(HERE/"figures"/"gland-scaling.svg",metadata={"Date":None})
plt.close(fig)
