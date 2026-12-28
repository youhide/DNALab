#!/usr/bin/env python3
"""Published aggregate evidence: access denominators and immune recovery."""
from pathlib import Path
import argparse,json,os
import numpy as np
HERE=Path(__file__).resolve().parent
def load():
    x=json.loads((HERE/"evidence.json").read_text())
    w=x["who_2025"];g=x["german_cohorts"];e=x["ethiopian_cohort"]
    assert all(0<=w[k]<=100 for k in ("know_status_percent","on_art_among_diagnosed_percent","suppressed_among_on_art_percent"))
    assert 0<g["complete_10_year_followup"]<=g["participants"]
    for cohort in (g,e):
        for r in cohort["cd4_median"]:
            if "iqr" in r:assert r["iqr"][0]<=r["cells_per_ul"]<=r["iqr"][1]
    return x
def cascade(w):
    a=w["know_status_percent"];b=a*w["on_art_among_diagnosed_percent"]/100;c=b*w["suppressed_among_on_art_percent"]/100
    return [100,a,b,c]
def render(out):
    x=load();w=x["who_2025"];g=x["german_cohorts"];e=x["ethiopian_cohort"]
    os.environ.setdefault("MPLCONFIGDIR",str(out/".cache"/"mpl"));os.environ.setdefault("XDG_CACHE_HOME",str(out/".cache"))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family":"DejaVu Sans","svg.hashsalt":"dnalab-021","axes.spines.top":False,"axes.spines.right":False})
    d=out/"figures";d.mkdir(parents=True,exist_ok=True)
    fig,axs=plt.subplots(1,3,figsize=(13.5,4.9),layout="constrained")
    a=cascade(w);y=np.arange(len(a))
    axs[0].barh(y,a,color=["#A7B5C3","#5872B0","#127C7B","#1D8A66"],height=.57)
    axs[0].set_xlim(0,114);axs[0].set_yticks(y,["All living with HIV","Know status","On ART","Suppressed"],fontsize=9);axs[0].invert_yaxis()
    for i,v in enumerate(a):axs[0].text(v+1,i,f"{v:.1f}%",va="center",fontsize=9)
    axs[0].set_title("WHO 2025 · cascade",loc="left",weight="bold",fontsize=10)
    axs[0].set_xlabel("Approximate % of all people living with HIV")
    years=[v["year"] for v in g["cd4_median"]];med=[v["cells_per_ul"] for v in g["cd4_median"]]
    axs[1].plot(years,med,"o--",color="#127C7B")
    for r in g["cd4_median"]:
        if "iqr" in r:axs[1].errorbar(r["year"],r["cells_per_ul"],yerr=[[r["cells_per_ul"]-r["iqr"][0]],[r["iqr"][1]-r["cells_per_ul"]]],color="#127C7B",capsize=3)
    axs[1].set_xticks(years);axs[1].set_ylim(0,900);axs[1].set_xlabel("Years from ART start");axs[1].set_ylabel("Median CD4 cells/µL; IQR where reported")
    axs[1].set_title("Germany · N=8,927 at entry\n740 completed 10 years",loc="left",weight="bold",fontsize=10)
    ee=e["cd4_median"];m=np.array([r["cells_per_ul"] for r in ee]);l=np.array([r["iqr"][0] for r in ee]);u=np.array([r["iqr"][1] for r in ee])
    axs[2].errorbar([0,1],m,yerr=[m-l,u-m],fmt="o",capsize=3,color="#C45B32")
    axs[2].set_xticks([0,1],["Baseline","End of observation"],rotation=12);axs[2].set_ylim(0,900)
    axs[2].set_ylabel("Median CD4 cells/µL; IQR")
    axs[2].set_title("Ethiopia · selected N=227\nMedian follow-up 12 years",loc="left",weight="bold",fontsize=10)
    for ax in axs:ax.grid(alpha=.18)
    fig.suptitle("HIV: treatment access, suppression and immune recovery are different endpoints\nPublished aggregate observations · no individual trajectories or cure estimates",weight="bold",fontsize=13)
    fig.savefig(d/"immune-recovery.svg",metadata={"Date":None},bbox_inches="tight");plt.close(fig)
    derived={"approximate_percent_all_people":dict(zip(["all","know_status","on_art","suppressed"],cascade(w))),
             "reported_treated_fraction_percent":100*w["reported_treated_millions"]/w["people_millions"],
             "german_complete_10_year_fraction_percent":100*g["complete_10_year_followup"]/g["participants"]}
    (d/"derived.json").write_text(json.dumps(derived,indent=2)+"\n")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--output",type=Path,default=HERE);render(p.parse_args().output)
