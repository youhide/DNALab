"""Illustrative arithmetic only; arbitrary trajectories, not a biological model."""
from pathlib import Path
import os
import numpy as np
HERE=Path(__file__).resolve().parent
os.environ.setdefault("MPLCONFIGDIR",str(HERE/".cache"/"mpl"))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.family":"DejaVu Sans","svg.hashsalt":"dnalab-simulation","axes.spines.top":False,"axes.spines.right":False})
t=np.arange(7)
drift=np.array([0,.2,.5,.8,1.1,1.4,1.8])
response=np.array([0,.6,1.2,1.0,.7,.4,.2])
mock=drift;treated=drift+response
fig,axs=plt.subplots(1,2,figsize=(11,3.8),layout="constrained")
axs[0].plot(t,mock,"o-",label="time-varying control",color="#8793A5")
axs[0].plot(t,treated,"o-",label="treated",color="#127C7B")
axs[0].set_title("Arbitrary log₂ abundance traces",loc="left",weight="bold")
axs[1].plot(t,treated-treated[0],"o-",label="baseline-only comparison",color="#C45B32")
axs[1].plot(t,treated-mock,"o-",label="time-matched comparison",color="#127C7B")
axs[1].set_title("The contrast changes when the control drifts",loc="left",weight="bold")
for ax in axs:
    ax.set_xlabel("illustrative time step");ax.set_ylabel("arbitrary units");ax.grid(alpha=.2);ax.legend(frameon=False)
fig.suptitle("SIMULATED EXAMPLE · not fit to any organism or measurement",weight="bold",fontsize=13)
out=HERE/"figures";out.mkdir(exist_ok=True)
fig.savefig(out/"control-drift-simulation.svg",bbox_inches="tight",metadata={"Date":None})
