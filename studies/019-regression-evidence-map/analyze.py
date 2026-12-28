#!/usr/bin/env python3
"""Reproduce a figure from explicitly attributed published clinical aggregates."""
from pathlib import Path
import json,argparse,os
import numpy as np
HERE=Path(__file__).resolve().parent
def load():
    x=json.loads((HERE/"evidence.json").read_text())
    for r in x["paired_histology"]:
        if not 0<=r["numerator"]<=r["denominator"] or r["denominator"]<=0:raise ValueError("invalid count")
    p=x["metastatic_pdac"]
    if sum(a["randomized"] for a in p["arms"])!=p["n_randomized"]:raise ValueError("trial group size")
    for a in p["arms"]:
        if not a["ci_low"]<=a["median"]<=a["ci_high"]:raise ValueError("invalid interval")
    return x
def render(out):
    x=load();os.environ.setdefault("MPLCONFIGDIR",str(out/".cache"/"mpl"));os.environ.setdefault("XDG_CACHE_HOME",str(out/".cache"))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family":"DejaVu Sans","svg.hashsalt":"dnalab-019","axes.spines.top":False,"axes.spines.right":False})
    d=out/"figures";d.mkdir(parents=True,exist_ok=True)
    fig,axs=plt.subplots(1,2,figsize=(12,5.1),layout="constrained")
    rows=x["paired_histology"];labels=[r["study"]+" · "+r["endpoint"] for r in rows]
    a=np.array([r["numerator"]/r["denominator"]*100 for r in rows]);y=np.arange(len(a))
    axs[0].barh(y,a,color=["#5872B0","#127C7B","#127C7B","#C45B32","#127C7B"],height=.58)
    axs[0].set_yticks(y,labels,fontsize=8);axs[0].invert_yaxis();axs[0].set_xlim(0,110)
    for i,r in enumerate(rows):axs[0].text(a[i]+1,i,f'{r["numerator"]}/{r["denominator"]}',va="center",fontsize=9)
    axs[0].set_xlabel("Percentage of study endpoint sample (not pooled)")
    axs[0].set_title("Liver after SVR · different clinical measures",loc="left",fontweight="bold",fontsize=10)
    p=x["metastatic_pdac"];arms=p["arms"];m=np.array([a["median"] for a in arms]);lo=np.array([a["ci_low"] for a in arms]);hi=np.array([a["ci_high"] for a in arms]);y=np.arange(len(arms))
    axs[1].errorbar(m,y,xerr=[m-lo,hi-m],fmt="o",capsize=4,color="#127C7B")
    axs[1].set_yticks(y,[a["label"] for a in arms],fontsize=8);axs[1].invert_yaxis();axs[1].set_xlim(0,14)
    axs[1].set_xlabel("Median overall survival (months), published 95% CI")
    axs[1].set_title("Metastatic PDAC · randomized trial, N=770",loc="left",fontweight="bold",fontsize=10)
    for ax in axs:ax.grid(axis="x",alpha=.2)
    fig.suptitle("Published endpoints are not interchangeable definitions of recovery\nDifferent denominators, measures, and populations — not treatment recommendations",weight="bold",fontsize=13)
    fig.savefig(d/"clinical-endpoints.svg",metadata={"Date":None},bbox_inches="tight");plt.close(fig)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--output",type=Path,default=HERE);render(p.parse_args().output)
