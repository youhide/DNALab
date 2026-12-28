#!/usr/bin/env python3
"""Published platelet aggregates and mathematical dependence of a composite score."""
from pathlib import Path
import argparse,json,os
import numpy as np
HERE=Path(__file__).resolve().parent
def load():
    x=json.loads((HERE/"evidence.json").read_text())
    t=x["toyama_2023"];a=x["advanced_fibrosis_2020"];h=x["historical_cohort"]
    assert t["year_5_platelet_n"]<=t["svr_baseline_n"]<=t["treated_total"]
    assert all(l<=m<=u for m,(l,u) in zip(a["platelet_medians_thousands_per_ul"],a["platelet_iqr"]))
    assert h["svr_participants"]<=h["participants"]
    return x
def relative_score_denominator(baseline,followup):
    """Dimensionless inverse-denominator illustration, NOT a clinical calculator."""
    assert baseline>0 and followup>0
    return baseline/followup
def render(out):
    x=load();t=x["toyama_2023"];a=x["advanced_fibrosis_2020"];h=x["historical_cohort"]
    os.environ.setdefault("MPLCONFIGDIR",str(out/".cache"/"mpl"));os.environ.setdefault("XDG_CACHE_HOME",str(out/".cache"))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family":"DejaVu Sans","svg.hashsalt":"dnalab-022","axes.spines.top":False,"axes.spines.right":False})
    d=out/"figures";d.mkdir(parents=True,exist_ok=True)
    fig,axs=plt.subplots(1,3,figsize=(12.5,4.4),layout="constrained")
    v=t["platelet_means_thousands_per_ul"];y=t["platelet_years"]
    axs[0].plot(y,v,"o--",color="#127C7B")
    for a0,b in zip(y,v):axs[0].annotate(str(b),(a0,b),xytext=(0,7),textcoords="offset points",ha="center")
    axs[0].set_xticks(y);axs[0].set_ylim(70,160);axs[0].set_ylabel("Mean platelet count (thousands/µL)")
    axs[0].set_xlabel("Study years relative to treatment")
    axs[0].set_title("Japan · 2023 cohort\nN=110 baseline; N=64 at year 5",loc="left",weight="bold",fontsize=10)
    v=np.array(a["platelet_medians_thousands_per_ul"]);l=np.array([q[0] for q in a["platelet_iqr"]]);u=np.array([q[1] for q in a["platelet_iqr"]])
    axs[1].errorbar([0,1],v,yerr=[v-l,u-v],fmt="o",capsize=4,color="#C45B32")
    axs[1].set_ylim(65,170);axs[1].set_xticks([0,1],a["timepoints"],rotation=12);axs[1].set_ylabel("Median platelet count (thousands/µL), IQR")
    axs[1].set_title("2020 study · N=915\nNo further change reported by SVR24",loc="left",weight="bold",fontsize=10)
    p=np.array([1,1.1,1.2,1.3,1.4,1.5]);axs[2].plot(p,1/p,color="#5872B0")
    axs[2].axhline(1,color="#667085",lw=.8)
    axs[2].set_xlabel("Hypothetical relative denominator");axs[2].set_ylabel("Relative inverse-denominator score")
    axs[2].set_title("Algebraic illustration only\nOther components held fixed",loc="left",weight="bold",fontsize=10)
    for ax in axs:ax.grid(alpha=.18)
    fig.suptitle("Platelet recovery is a measurable change, not proof of fibrosis reversal\nPublished group aggregates and a separate dimensionless arithmetic illustration",weight="bold",fontsize=13)
    fig.savefig(d/"platelet-context.svg",metadata={"Date":None},bbox_inches="tight");plt.close(fig)
    result={"toyama_mean_platelet_difference_baseline_year5_percent":100*(t["platelet_means_thousands_per_ul"][-1]/t["platelet_means_thousands_per_ul"][0]-1),
            "toyama_year5_observed_fraction_percent":100*t["year_5_platelet_n"]/t["svr_baseline_n"],
            "inverse_denominator_example_1_25":relative_score_denominator(1,1.25)}
    (d/"derived.json").write_text(json.dumps(result,indent=2)+"\n")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--output",type=Path,default=HERE);render(p.parse_args().output)
