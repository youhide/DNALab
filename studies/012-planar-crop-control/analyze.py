#!/usr/bin/env python3
"""Non-biological planar graph controls with known adjacency and crop geometry."""
from pathlib import Path
import argparse,importlib.util,os
import numpy as np,pandas as pd
from scipy.spatial import Delaunay
HERE=Path(__file__).resolve().parent
def prior():
    spec=importlib.util.spec_from_file_location("degree_context",HERE.parent/"011-degree-context-audit"/"analyze.py")
    m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m
def planar_graph(kind,seed):
    # Artificial points in [-1, 1]^2. No biological material or parameters.
    rng=np.random.default_rng(seed)
    if kind=="uniform":
        p=rng.uniform(-1,1,size=(2500,2))
    elif kind=="jittered":
        x=np.linspace(-.98,.98,50);xx,yy=np.meshgrid(x,x);p=np.column_stack([xx.ravel(),yy.ravel()])
        p+=rng.uniform(-.014,.014,size=p.shape)
    else:raise ValueError("unknown geometry")
    t=Delaunay(p);g={i:set() for i in range(len(p))}
    for u,v,w in t.simplices:
        for a,b in ((u,v),(v,w),(u,w)):
            g[int(a)].add(int(b));g[int(b)].add(int(a))
    return p,g,set(map(int,t.convex_hull.ravel()))
def crop(points,width,height):
    return set(np.flatnonzero((abs(points[:,0])<width/2)&(abs(points[:,1])<height/2)).tolist())
def guarded_nodes(g,keep):
    return {i for i in keep if g[i]<=keep}
def edge_corr(g,edge_nodes,degree_nodes=None):
    edges=sorted((u,v) for u in edge_nodes for v in g[u]&edge_nodes if u<v)
    if not edges:return float("nan")
    degree={u:len(g[u]) if degree_nodes is None else len(g[u]&degree_nodes) for u in edge_nodes}
    z=np.array([(degree[u],degree[v]) for u,v in edges],dtype=float)
    m=z.mean();den=(z*z).mean()-m*m
    return float((np.prod(z,axis=1).mean()-m*m)/den) if den>1e-12 else float("nan")
def paired_interval(values,seed=123):
    # Quantiles of resampled independent simulation-seed averages. These are
    # Monte Carlo summaries for a mathematical model, never biological CIs.
    rng=np.random.default_rng(seed);a=np.asarray(values,dtype=float)
    r=a[rng.integers(0,len(a),size=(4000,len(a)))].mean(axis=1)
    return float(a.mean()),float(np.quantile(r,.00625)),float(np.quantile(r,.99375))
GEOMS=("uniform","jittered")
WINDOWS={"small_square":(.3,.3),"medium_square":(.6,.6),"large_square":(1.2,1.2),"matched_square":(.8,.8),"matched_rectangle":(1.6,.4)}
def run(out):
    comparison=prior();rows=[];examples={}
    for kind in GEOMS:
        for seed in range(40):
            pts,g,hull=planar_graph(kind,seed)
            for name,(w,h) in WINDOWS.items():
                keep=crop(pts,w,h)
                if keep&hull:raise ValueError("crop reached outer hull")
                r=comparison.compare(g,keep)
                guard=guarded_nodes(g,keep)
                # On the same original crop edges, endpoints in guard have no
                # missing neighbours relative to crop. Their original and crop
                # endpoint degree MUST be equal, whether or not they touch guard.
                assert all(len(g[u])==len(g[u]&keep) for u in guard)
                guarded_edges=sum(len(g[u]&guard) for u in guard)//2
                # Known complete-graph degrees with a one-neighbour halo:
                # retain the original ROI edge set and compute degrees before
                # dropping halo nodes. This is the direct same-edge correction.
                halo=keep|{v for u in keep for v in g[u]}
                halo_r=edge_corr(g,keep,halo)
                if not np.isclose(halo_r,r[2],atol=1e-10):raise ValueError("halo failed exact correction")
                guard_ref=edge_corr(g,guard)
                guard_est=edge_corr(g,guard,keep)
                if not np.isclose(guard_ref,guard_est,atol=1e-10,equal_nan=True):raise ValueError("guard failed same-edge correction")
                rows.append((kind,seed,name,w,h,len(guard),guarded_edges,*r,halo_r,guard_ref,guard_est,abs(guard_est-r[2]),abs(halo_r-r[2])))
            if seed==0:examples[kind]=(pts,g,crop(pts,.8,.8),crop(pts,1.6,.4))
    cols=["geometry","seed","window","width","height","guarded_nodes","guarded_edges","nodes","edges","original_degree_r","induced_degree_r","difference","mean_endpoint_loss","original_covariance","loss_covariance","cross_covariance_sum","induced_covariance","residual","loss_endpoint_fraction","halo_correction_r","guard_ground_truth_r","guard_crop_degree_r","guard_vs_roi_abs_error","halo_vs_roi_abs_error"]
    r=pd.DataFrame(rows,columns=cols)
    if r.difference.isna().any():raise ValueError("unexpected undefined primary correlation")
    res=out/"results";res.mkdir(parents=True,exist_ok=True)
    r.to_csv(res/"synthetic-crops.csv",index=False,float_format="%.10g")
    summary=r.groupby(["geometry","window"]).agg(seeds=("seed","size"),average_nodes=("nodes","mean"),mean_loss=("mean_endpoint_loss","mean"),mean_difference=("difference","mean"),positive_shift=("difference",lambda a:int((a>0).sum())),flips=("original_degree_r",lambda a:int(((a<0)&(r.loc[a.index,"induced_degree_r"]>0)).sum()))).reset_index()
    tests=[]
    for i,kind in enumerate(GEOMS):
        a=r[r.geometry==kind].pivot(index="seed",columns="window",values="difference")
        for j,(name,x,y) in enumerate([("small_minus_large","small_square","large_square"),("rectangle_minus_equal_area_square","matched_rectangle","matched_square")]):
            v=a[x]-a[y]
            mean,lo,hi=paired_interval(v,987+i*2+j)
            tests.append((kind,name,len(v),mean,lo,hi,int((v>0).sum())))
    summary.to_csv(res/"window-summary.csv",index=False,float_format="%.10g")
    est=r.groupby(["geometry","window"]).agg(seeds=("seed","size"),mean_induced_abs_error=("difference",lambda z:np.mean(np.abs(z))),max_halo_abs_error=("halo_vs_roi_abs_error","max"),valid_guard=("guard_crop_degree_r","count"),mean_guard_abs_error=("guard_vs_roi_abs_error","mean"),mean_roi_edges=("edges","mean"),mean_guard_edges=("guarded_edges","mean")).reset_index()
    est.to_csv(res/"estimator-summary.csv",index=False,float_format="%.10g")
    test=pd.DataFrame(tests,columns=["geometry","contrast","seeds","mean_paired_difference","bonferroni_bootstrap_00625","bonferroni_bootstrap_99375","positive_seed_differences"])
    test.to_csv(res/"paired-simulation-contrasts.csv",index=False,float_format="%.10g")
    render(out,r,examples);print(summary.to_string(index=False));print(test.to_string(index=False));print(est.to_string(index=False))
def render(out,r,examples):
    os.environ.setdefault("MPLCONFIGDIR",str(out/".cache"/"mpl"));os.environ.setdefault("XDG_CACHE_HOME",str(out/".cache"))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle
    plt.rcParams.update({"font.family":"DejaVu Sans","svg.hashsalt":"dnalab-study-012","axes.spines.top":False,"axes.spines.right":False})
    dest=out/"figures";dest.mkdir(exist_ok=True)
    def save(fig,name):
        fig.savefig(dest/(name+".svg"),bbox_inches="tight",metadata={"Date":None});fig.savefig(dest/(name+".png"),dpi=160,bbox_inches="tight");plt.close(fig)
    fig,axs=plt.subplots(1,2,figsize=(10.5,5),layout="constrained")
    for ax,(kind,(p,g,square,rect)) in zip(axs,examples.items()):
        # A point cloud is synthetic; only show the crop windows and their
        # known points, not any suggestion of tissue or cells.
        q=np.flatnonzero((abs(p[:,0])<=.9)&(abs(p[:,1])<=.65));ax.scatter(p[q,0],p[q,1],color="#A8B1BE",s=4,alpha=.65,rasterized=True)
        ax.add_patch(Rectangle((-.4,-.4),.8,.8,fill=False,edgecolor="#127C7B",lw=2,label="square"))
        ax.add_patch(Rectangle((-.8,-.2),1.6,.4,fill=False,edgecolor="#C45B32",lw=2,label="same-area rectangle"))
        ax.set_xlim(-.92,.92);ax.set_ylim(-.68,.68);ax.set_aspect("equal");ax.set_title(kind.capitalize()+" artificial point geometry",loc="left",weight="bold");ax.legend(frameon=False,fontsize=8)
    fig.suptitle("SIMULATED POINT SETS · crop shapes with identical area",weight="bold",fontsize=14)
    save(fig,"crop-geometry")
    fig,axs=plt.subplots(1,2,figsize=(11.3,4.8),layout="constrained")
    for ax,kind,color in zip(axs,GEOMS,("#127C7B","#BA642F")):
        for i,name in enumerate(WINDOWS):
            q=r[(r.geometry==kind)&(r.window==name)]
            ax.scatter(i+np.linspace(-.14,.14,len(q)),q.difference,s=19,color=color,alpha=.55)
            ax.plot([i-.2,i+.2],[q.difference.mean()]*2,color="#28334A",lw=2)
        ax.axhline(0,color="#667085",lw=.8);ax.set_xticks(range(5),["small\nsquare","medium\nsquare","large\nsquare","equal-area\nsquare","equal-area\nrectangle"],rotation=20,ha="right")
        ax.set_ylim(-.02,.6);ax.set_ylabel("Induced minus known original correlation");ax.set_title(kind.capitalize()+" point geometry · 40 seeds",loc="left",weight="bold");ax.grid(axis="y",alpha=.2)
    fig.suptitle("SIMULATED PLANAR GRAPHS · crop shape and size sensitivity\nEach point is one artificial seed, not a specimen",weight="bold",fontsize=13)
    save(fig,"crop-shift")
    fig,axs=plt.subplots(1,2,figsize=(11.6,4.5),layout="constrained")
    for ax,kind,color in zip(axs,GEOMS,("#127C7B","#BA642F")):
        q=r[(r.geometry==kind)&r.window.isin(["small_square","medium_square","large_square"])]
        for i,name in enumerate(["small_square","medium_square","large_square"]):
            v=q[q.window==name]
            for off,col,label,co in [(-.18,"difference","induced","#C45B32"),(0,"guard_vs_roi_abs_error","guard","#6374AA"),(.18,"halo_vs_roi_abs_error","halo","#127C7B")]:
                ar=v[col].dropna().abs()
                ax.scatter(i+off+np.linspace(-.035,.035,len(ar)),ar,color=co,s=14,alpha=.45,label=label if i==0 else None)
                ax.plot([i+off-.055,i+off+.055],[ar.mean()]*2,color=co,lw=2)
        ax.set_xticks(range(3),["small","medium","large"]);ax.set_ylim(-.02,.6);ax.set_ylabel("Absolute error vs full-degree ROI reference");ax.set_title(kind.capitalize()+" artificial point geometry",loc="left",weight="bold");ax.legend(frameon=False);ax.grid(axis="y",alpha=.2)
    fig.suptitle("SIMULATED ESTIMATORS · halo preserves exact degrees; guard changes edges",weight="bold",fontsize=13)
    save(fig,"estimator-audit")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--output",type=Path,default=HERE);a=p.parse_args();run(a.output)
