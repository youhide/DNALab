from pathlib import Path
import os
import numpy as np,pandas as pd
def render(out,df):
    os.environ.setdefault("MPLCONFIGDIR",str(out/".cache"/"mpl"))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family":"DejaVu Sans","svg.hashsalt":"dnalab-study-005","axes.spines.top":False,"axes.spines.right":False})
    fig,axs=plt.subplots(1,2,figsize=(12,5.6),layout="constrained")
    for ax,kind,title in zip(axs,("mouse","plant"),("Mouse HSPC · 3 libraries per cell","Arabidopsis 90m · 2 libraries per cell")):
        a=df[df.dataset==kind];markers=list(a[a["filter"]=="primary"].marker)
        for off,filter_,color in ((-.12,"primary","#127C7B"),(.12,"strict","#C45B32")):
            r=a[a["filter"]==filter_].set_index("marker").reindex(markers)
            y=np.arange(len(r))+off
            valid=r.log2FoldChange.notna()&r.lfcSE.notna()
            ax.errorbar(r.log2FoldChange[valid],y[valid],xerr=1.96*r.lfcSE[valid],fmt="o",capsize=3,color=color,label=filter_)
            for p,yy,q in zip(r.log2FoldChange[valid],y[valid],r.padj[valid],strict=True):
                if q<.05:ax.annotate("*",(p,yy),xytext=(8,0),textcoords="offset points",ha="left",va="center",fontsize=11,weight="bold",color=color)
        ax.set_yticks(range(len(markers)),markers);ax.set_ylim(len(markers)-.5,-.5);
        if kind=="plant":ax.text(.06,len(markers)-1,"not estimable (no assigned counts)",va="center",color="#667085",fontsize=10)
        ax.axvline(0,color="#98A2B3",lw=1);ax.grid(axis="x",alpha=.2);ax.set_title(title,loc="left",weight="bold")
        ax.set_xlabel("WT minus mutant log₂ treatment effect")
        ax.legend(frameon=False,loc="lower right")
    fig.suptitle("Count-level interaction estimates · filter sensitivity\nNominal 95% Wald intervals; * BH q<0.05 within model",fontsize=14,weight="bold")
    dest=out/"figures";dest.mkdir(parents=True,exist_ok=True)
    fig.savefig(dest/"model-effects.svg",bbox_inches="tight",metadata={"Date":None});fig.savefig(dest/"model-effects.png",dpi=160,bbox_inches="tight");plt.close(fig)
