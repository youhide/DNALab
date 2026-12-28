#!/usr/bin/env python3
"""Independent descriptive checks of deposited Arabidopsis cell adjacency."""
from pathlib import Path
import argparse,hashlib,json,os,subprocess,tempfile
import numpy as np,pandas as pd
from PIL import Image
HERE=Path(__file__).resolve().parent
def fetch(cache,offline):
    cache.mkdir(parents=True,exist_ok=True)
    inputs=json.loads((HERE/"inputs.json").read_text());files={}
    for name,s in inputs.items():
        path=cache/name
        if not path.exists():
            if offline:raise ValueError("missing cached input "+name)
            with tempfile.NamedTemporaryFile(dir=cache,delete=False) as f:tmp=Path(f.name)
            try:
                subprocess.run(["curl","--fail","--silent","--show-error","--location","--max-time","60","--output",str(tmp),s["url"]],check=True)
                if hashlib.sha256(tmp.read_bytes()).hexdigest()!=s["sha256"]:raise ValueError("checksum "+name)
                tmp.replace(path)
            finally:tmp.unlink(missing_ok=True)
        if hashlib.sha256(path.read_bytes()).hexdigest()!=s["sha256"]:raise ValueError("checksum "+name)
        files[name]=path
    return inputs,files
def read_graph(path):
    a={int(k):v for k,v in json.loads(path.read_text()).items()}
    if 0 not in a:raise ValueError("missing background ID")
    g={}
    for k,v in a.items():
        n=v["neighbours"]
        if len(n)!=len(set(n)) or k in n or not set(n)<=set(a):raise ValueError("malformed adjacency")
        if k and v["num_neighbours"]!=len(set(n)-{0}):raise ValueError("degree mismatch")
        if k and ("centroid_x" in v or "centroid_y" in v) and not np.isfinite([v["centroid_x"],v["centroid_y"]]).all():raise ValueError("nonfinite centroid")
        g[k]=set(n)
    if any(k not in g[j] for k,ns in g.items() for j in ns):raise ValueError("asymmetric adjacency")
    return a,g
def interior(g,depth):
    border={k for k in g if k and 0 in g[k]}
    excluded={0}|border
    if depth==2:
        excluded|={i for k in border for i in g[k]}
    elif depth!=1:raise ValueError("depth")
    return set(g)-excluded
def edges(g):
    return {(k,j) for k,ns in g.items() if k for j in ns if j>k}
def label_edges(path):
    rgb=np.asarray(Image.open(path).convert("RGB"),dtype=np.int64)
    a=rgb[:,:,0]*65536+rgb[:,:,1]*256+rgb[:,:,2]
    e=set()
    for x,y in ((a[1:,:],a[:-1,:]),(a[:,1:],a[:,:-1])):
        m=(x!=y)&(x!=0)&(y!=0)
        e.update(map(tuple,np.unique(np.sort(np.column_stack([x[m],y[m]]),axis=1),axis=0)))
    return set(np.unique(a)),e,a.shape
def run(out,cache,offline):
    manifest,files=fetch(cache,offline);out.mkdir(parents=True,exist_ok=True);res=out/"results";res.mkdir(exist_ok=True)
    graphs={};rows=[];hist=[];qcs=[]
    for name,s in manifest.items():
        if s["kind"]!="adjacency":continue
        a,g=read_graph(files[name]);graphs[s["leaf"],s["frame"]]=(a,g)
        for depth in (1,2):
            keep=interior(g,depth);degrees=np.array([len(g[k]-{0}) for k in keep],dtype=int)
            rows.append((s["leaf"],s["stage"],s["frame"],depth,len(g)-1,len(keep),float(degrees.mean()) if len(keep) else np.nan,float(degrees.std()) if len(keep) else np.nan,100*float((degrees==6).mean()) if len(keep) else np.nan))
            for d,n in zip(*np.unique(degrees,return_counts=True)):
                hist.append((s["leaf"],s["stage"],s["frame"],depth,int(d),int(n)))
    for name,s in manifest.items():
        if s["kind"]!="label_png":continue
        _,g=graphs[s["leaf"],s["frame"]];ids,pix,shape=label_edges(files[name]);dep=edges(g)
        if ids!=set(g):raise ValueError("label ID mismatch")
        qcs.append((s["leaf"],s["frame"],*shape,len(ids)-1,len(pix),len(dep),len(pix&dep),len(pix-dep),len(dep-pix)))
    rows=pd.DataFrame(rows,columns=["leaf","stage","frame","border_depth","total_cells","included_cells","mean_degree","degree_sd","degree_6_pct"])
    hist=pd.DataFrame(hist,columns=["leaf","stage","frame","border_depth","degree","count"])
    qc=pd.DataFrame(qcs,columns=["leaf","frame","height_px","width_px","nonbackground_ids","pixel_face_edges","deposited_edges","shared_edges","pixel_only","deposited_only"])
    rows.to_csv(res/"snapshot-summary.csv",index=False,float_format="%.8g");hist.to_csv(res/"degree-histograms.csv",index=False);qc.to_csv(res/"label-adjacency-qc.csv",index=False)
    render(out,rows,hist,graphs)
    print(rows.to_string(index=False));print(qc.to_string(index=False))
def render(out,rows,hist,graphs):
    os.environ.setdefault("MPLCONFIGDIR",str(out/".cache"/"mpl"));os.environ.setdefault("XDG_CACHE_HOME",str(out/".cache"))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family":"DejaVu Sans","svg.hashsalt":"dnalab-study-008","axes.spines.top":False,"axes.spines.right":False})
    figdir=out/"figures";figdir.mkdir(exist_ok=True)
    def save(fig,name):
        fig.savefig(figdir/(name+".svg"),bbox_inches="tight",metadata={"Date":None});fig.savefig(figdir/(name+".png"),dpi=160,bbox_inches="tight");plt.close(fig)
    fig,axs=plt.subplots(1,2,figsize=(11,4.5),layout="constrained")
    last=rows.query("stage == 'last'")
    for depth,off,color in ((1,-.12,"#127C7B"),(2,.12,"#C45B32")):
        r=last[last.border_depth==depth];x=np.arange(len(r))+off
        axs[0].scatter(x,r.degree_6_pct,label=f"depth {depth}",color=color,s=48)
        for xx,yy,n in zip(x,r.degree_6_pct,r.included_cells): 
            if np.isfinite(yy):axs[0].annotate(str(n),(xx,yy),xytext=(0,7 if depth==1 else -10),textcoords="offset points",ha="center",fontsize=7,color=color)
    # Reference interval from the selected prior samples, not a confidence band.
    reference=pd.read_csv(HERE.parent/"007-tissue-topology"/"results"/"sample-summary.csv").degree_6_pct
    axs[0].axhspan(reference.min(),reference.max(),color="#8592A3",alpha=.16,label="007 five sample range")
    axs[0].set_xticks(range(len(last)//2),last[last.border_depth==1].leaf,rotation=35,ha="right")
    axs[0].set_ylabel("Six-neighbour cells (%)");axs[0].set_title("Last available image per leaf",loc="left",weight="bold");axs[0].legend(frameon=False,fontsize=8);axs[0].grid(axis="y",alpha=.2)
    for leaf,r in hist.query("stage == 'last' and border_depth == 1").groupby("leaf",sort=False):
        d=r.set_index("degree")["count"].reindex(range(1,16),fill_value=0)
        axs[1].plot(d.index,100*d/d.sum(),marker="o",ms=3,label=leaf,alpha=.85)
    axs[1].set_xlabel("Deposited neighbour count");axs[1].set_ylabel("Included cells (%)");axs[1].set_title("Individual leaf distributions",loc="left",weight="bold");axs[1].legend(frameon=False,fontsize=8,ncol=2);axs[1].grid(alpha=.2)
    fig.suptitle("Arabidopsis pavement-cell adjacency · seven deposited leaves\nLabels next to markers: retained cell counts; no common elapsed time assumed",weight="bold",fontsize=13)
    save(fig,"leaf-distributions")
    # Plot newly constructed numerical point maps, not copies of raw images.
    fig,axs=plt.subplots(1,2,figsize=(9.6,5.4),layout="constrained")
    for ax,frame in zip(axs,("T00","T11")):
        a,g=graphs["2823_PA",frame];keep=interior(g,1)
        outer=set(g)-keep-{0}
        for nodes,color,size in [(outer,"#D6DCE3",4)]:
            ax.scatter([a[i]["centroid_x"] for i in nodes],[a[i]["centroid_y"] for i in nodes],s=size,c=color,linewidth=0,label="excluded edge")
        p=sorted(keep)
        pts=ax.scatter([a[i]["centroid_x"] for i in p],[a[i]["centroid_y"] for i in p],s=11,c=[len(g[i]-{0}) for i in p],cmap="viridis",vmin=1,vmax=12,linewidth=0)
        ax.legend(frameon=False,loc="lower left",fontsize=8);ax.set_title(f"2823_PA · {frame} · {len(p)} included",loc="left",weight="bold");ax.set_aspect("equal");ax.invert_yaxis();ax.set_xlabel("Image x (pixels)");ax.set_ylabel("Image y (pixels)")
    fig.colorbar(pts,ax=axs,label="Deposited neighbour count",shrink=.7)
    fig.suptitle("Measured centroid map · data points, not microscope photographs",weight="bold",fontsize=13)
    save(fig,"centroid-map")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--offline",action="store_true");p.add_argument("--output",type=Path,default=HERE);p.add_argument("--cache",type=Path,default=HERE/".cache");a=p.parse_args();run(a.output,a.cache,a.offline)
