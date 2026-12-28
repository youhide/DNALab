"""Abstract finite-network random-walk illustration, not a model of living cells."""
from pathlib import Path
import argparse,os
import numpy as np,pandas as pd
HERE=Path(__file__).resolve().parent
def graph_pair():
    n=16;half=8
    def ring(offset,length):return [(offset+i,offset+(i+1)%length) for i in range(length)]
    a=ring(0,n)+[(i,i+half) for i in range(half)]
    b=ring(0,half)+ring(half,half)+[(i,i+4) for i in (1,2,3,9,10,11)]+[(0,8),(4,12)]
    def matrix(edges):
        m=np.zeros((n,n),dtype=int)
        for i,j in edges:
            if i==j or m[i,j]:raise ValueError("invalid graph")
            m[i,j]=m[j,i]=1
        assert (m.sum(axis=1)==3).all()
        return m
    return matrix(a),matrix(b)
def walk(m,steps=20):
    # Lazy walk: probability of stay 1/2, move to uniform neighbour 1/2.
    # The state variable is a unitless probability, not a biological substance.
    p=np.zeros(16);p[:8]=1/8
    t=.5*np.eye(16)+.5*m/m.sum(axis=1)[:,None]
    history=[p.copy()]
    for _ in range(steps):
        p=p@t;history.append(p.copy())
    return np.array(history)
def render(out,a,b,wa,wb):
    os.environ.setdefault("MPLCONFIGDIR",str(out/".cache"/"mpl"))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family":"DejaVu Sans","svg.hashsalt":"dnalab-topology-simulation","axes.spines.top":False,"axes.spines.right":False})
    fig,axs=plt.subplots(1,3,figsize=(12.4,4.3),layout="constrained")
    angle=np.arange(8)*2*np.pi/8
    xy=np.vstack([np.column_stack([np.cos(angle)-1.4,np.sin(angle)]),np.column_stack([np.cos(angle+.37)+1.4,np.sin(angle+.37)])])
    # Label geometry is fixed in both panels; network edges define the adjacency.
    for ax,m,title in [(axs[0],a,"A · many cross-group links"),(axs[1],b,"B · two cross-group links")]:
        for i,j in zip(*np.where(np.triu(m)>0)):
            across=(i<8)!=(j<8)
            ax.plot(xy[[i,j],0],xy[[i,j],1],color="#D58946" if across else "#8996A8",alpha=.75,lw=1.4,zorder=1)
        ax.scatter(*xy[:8].T,s=110,color="#127C7B",edgecolor="white",zorder=2);ax.scatter(*xy[8:].T,s=110,color="#A58AD4",edgecolor="white",zorder=2)
        ax.set_title(title,fontsize=11,weight="bold");ax.set_aspect("equal");ax.axis("off")
    axs[2].plot(wa[:,8:].sum(axis=1),color="#127C7B",lw=2,label="Graph A")
    axs[2].plot(wb[:,8:].sum(axis=1),color="#A58AD4",lw=2,label="Graph B")
    axs[2].set_xlabel("Abstract step");axs[2].set_ylabel("Probability in right group");axs[2].set_ylim(0,.52);axs[2].set_title("Same node degree, different connectivity",fontsize=11,weight="bold");axs[2].legend(frameon=False);axs[2].grid(alpha=.2)
    fig.suptitle("SIMULATED NETWORKS · 16 nodes, all degree 3, not biological tissue",weight="bold",fontsize=14)
    dest=out/"figures";dest.mkdir(exist_ok=True)
    fig.savefig(dest/"abstract-connectivity.svg",bbox_inches="tight",metadata={"Date":None});fig.savefig(dest/"abstract-connectivity.png",dpi=160,bbox_inches="tight");plt.close(fig)
def run(out):
    a,b=graph_pair();wa,wb=walk(a),walk(b);res=out/"results";res.mkdir(exist_ok=True,parents=True)
    pd.DataFrame({"step":range(len(wa)),"graph_A_right_probability":wa[:,8:].sum(axis=1),"graph_B_right_probability":wb[:,8:].sum(axis=1)}).to_csv(res/"toy-walk.csv",index=False,float_format="%.10g")
    render(out,a,b,wa,wb)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--output",type=Path,default=HERE);run(p.parse_args().output)
