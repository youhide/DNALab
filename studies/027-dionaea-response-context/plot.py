import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent
d=json.loads((ROOT/"results/summary.json").read_text())
q=next(x for x in d["thresholds"] if x["q"]==.05)
plt.rcParams.update({"svg.hashsalt":"dionaea-027","font.family":"DejaVu Sans","font.size":10,"axes.spines.top":False,"axes.spines.right":False})
fig,axs=plt.subplots(1,2,figsize=(11,4.8),layout="constrained")
labels=["1h only","Both","24h only","24h detected,\nnot tested at 1h"]
v=[q["only_one"],q["both"],q["only_twentyfour"],q["twentyfour_hour_sig_untested_other"]]
b=axs[0].bar(labels,v,color=["#42789e","#9365a7","#d08c51","#bdbdc4"])
axs[0].bar_label(b);axs[0].set_ylim(0,max(v)*1.17)
axs[0].set(title="Published q≤0.05, matched target IDs",ylabel="Detected targets")
rs=d["ranks"];x=[str(z["k"]) for z in rs];y=[z["fraction"]*100 for z in rs]
b=axs[1].bar(x,y,color="#507c83");axs[1].bar_label(b,labels=[f"{z:.1f}%" for z in y]);axs[1].set_ylim(0,17)
axs[1].set(title="Overlap among top-ranked common targets",xlabel="Number of top p-value ranks per time",ylabel="Shared fraction (%)")
fig.suptitle("Dionaea: one-hour versus 24-hour published response tests",fontsize=14,fontweight="bold")
fig.savefig(ROOT/"figures/response-context.svg",metadata={"Date":None})
