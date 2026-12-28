#!/usr/bin/env python3
"""Extract contact graphs from deposited binary animal epithelial segmentations."""
from pathlib import Path
import argparse,hashlib,io,json,os,re,subprocess,tempfile,zipfile
import numpy as np,pandas as pd
from PIL import Image
from scipy import ndimage as ndi
HERE=Path(__file__).resolve().parent
SOURCE="https://raw.githubusercontent.com/ComplexOrganizationOfLivingMatter/Epigraph/13e8a4eca973d7905016d77fd188dd7d36519713/DatasetOfImages.zip"
SHA="1b2346f067b43155633f13a8b1a6beba3e7deb309f58907239b58503df333f2e"
def digest(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda:f.read(1024*1024),b""):h.update(b)
    return h.hexdigest()
def fetch(cache,offline):
    cache.mkdir(parents=True,exist_ok=True);p=cache/"DatasetOfImages.zip"
    if not p.exists():
        if offline:raise ValueError("missing input")
        with tempfile.NamedTemporaryFile(dir=cache,delete=False) as f:tmp=Path(f.name)
        try:
            subprocess.run(["curl","--fail","--silent","--show-error","--location","--max-time","180","--output",str(tmp),SOURCE],check=True)
            if digest(tmp)!=SHA:raise ValueError("source checksum")
            tmp.replace(p)
        finally:tmp.unlink(missing_ok=True)
    if digest(p)!=SHA:raise ValueError("source checksum")
    return p
def masks(path):
    with zipfile.ZipFile(path) as z:
        selected=[]
        for f in z.infolist():
            k=re.fullmatch(r"Epigraph - set of images/(dWL|dWP)/\1([0-9]+)\.bmp",f.filename)
            if k: selected.append((k.group(1),int(k.group(2)),f))
        expected={("dWL",i) for i in range(1,16)}|{("dWP",i) for i in range(1,17)}
        if len(selected)!=31 or {(s,i) for s,i,_ in selected}!=expected:raise ValueError("unexpected image list")
        for stage,i,f in sorted(selected):
            if f.file_size>4_000_000:raise ValueError("unexpected BMP size")
            b=z.read(f)
            with Image.open(io.BytesIO(b)) as im:
                a=np.asarray(im.convert("RGB"))
            if not ((a==0)|(a==255)).all() or not (a[:,:,0]==a[:,:,1]).all() or not (a[:,:,0]==a[:,:,2]).all():raise ValueError("not binary monochrome")
            yield stage,i,a[:,:,0],hashlib.sha256(b).hexdigest()
def infer(a):
    lab,n=ndi.label(a==0) # four-connected black regions, white network of boundaries
    if n<1:raise ValueError("no interior")
    size=np.bincount(lab.ravel(),minlength=n+1)
    # No cell growth inference: assign white pixels to nearest black label to
    # define a reproducible digital interface (ties are implementation dependent).
    ix=ndi.distance_transform_edt(lab==0,return_distances=False,return_indices=True)
    filled=lab[tuple(ix)]
    if (filled==0).any():raise ValueError("unassigned face")
    edge=np.unique(np.concatenate([filled[0],filled[-1],filled[:,0],filled[:,-1],lab[0],lab[-1],lab[:,0],lab[:,-1]]))
    outside=set(map(int,edge))-{0}
    small={i for i in range(1,n+1) if size[i]<10}
    bad=outside|small
    pairs=[]
    for x,y in ((filled[1:,:],filled[:-1,:]),(filled[:,1:],filled[:,:-1])):
        m=x!=y
        pairs.append(np.sort(np.column_stack([x[m],y[m]]),axis=1))
    edges,cnt=np.unique(np.vstack(pairs),axis=0,return_counts=True)
    contacts={(int(u),int(v)):int(q) for (u,v),q in zip(edges,cnt,strict=True)}
    return lab,filled,contacts,bad,outside,small
def graph_from_contacts(contacts,n,minimum=1):
    g={i:set() for i in range(1,n+1)}
    for (u,v),length in contacts.items():
        if length>=minimum:g[u].add(v);g[v].add(u)
    return g
def retained(g,bad,depth):
    if depth not in (1,2):raise ValueError("border depth")
    excluded=set(bad)
    for _ in range(depth):
        excluded|={v for u in excluded for v in g[u]}
    return set(g)-excluded
def cell_degrees(g,keep):
    return np.array([len(g[k]) for k in sorted(keep)],dtype=int)
def run(out,cache,offline):
    path=fetch(cache,offline);res=out/"results";res.mkdir(parents=True,exist_ok=True)
    rows=[];hist=[];qc=[];maps={}
    for stage,i,a,sha in masks(path):
        lab,filled,contacts,bad,outside,small=infer(a);n=int(lab.max());g1=graph_from_contacts(contacts,n)
        qc.append((stage,i,*a.shape,n,len(outside),len(small),len(bad),len(contacts),sha))
        for threshold in (1,3,5):
            g=graph_from_contacts(contacts,n,threshold)
            for depth in (1,2):
                keep=retained(g1,bad,depth)
                d=cell_degrees(g,keep)
                rows.append((stage,i,threshold,depth,len(keep),d.mean() if len(d) else np.nan,d.std() if len(d) else np.nan,100*np.mean(d==6) if len(d) else np.nan,len(contacts),sum(len(v) for v in g.values())//2))
                hist.extend((stage,i,threshold,depth,int(k),int(c)) for k,c in zip(*np.unique(d,return_counts=True)))
        if i==1:
            g=graph_from_contacts(contacts,n,3);keep=retained(g1,bad,1)
            centers=ndi.center_of_mass(np.ones(lab.shape),lab,index=range(1,n+1))
            # Numerical point map only; not copied original imagery.
            maps[stage]=(np.asarray(centers),g,keep,bad)
    rows=pd.DataFrame(rows,columns=["stage","image","min_contact_px","border_depth","included_cells","mean_degree","degree_sd","degree_6_pct","all_contact_pairs","threshold_pairs"])
    hist=pd.DataFrame(hist,columns=["stage","image","min_contact_px","border_depth","degree","count"])
    qc=pd.DataFrame(qc,columns=["stage","image","height_px","width_px","black_components","outside_labels","tiny_labels","bad_labels","contact_pairs","member_sha256"])
    rows.to_csv(res/"image-summary.csv",index=False,float_format="%.8g")
    grouped=rows.groupby(["stage","min_contact_px","border_depth"]).agg(images=("image","size"),retained=("included_cells","sum"),mean6=("degree_6_pct","mean"),sd6_across_images=("degree_6_pct","std"),min6=("degree_6_pct","min"),max6=("degree_6_pct","max"))
    grouped.to_csv(res/"image-group-summary.csv",float_format="%.8g")
    hist.to_csv(res/"degree-histograms.csv",index=False);qc.to_csv(res/"image-qc.csv",index=False)
    render(out,rows,hist,maps)
    print(rows.groupby(["stage","min_contact_px","border_depth"]).agg(n_images=("image","size"),retained=("included_cells","sum"),mean=("degree_6_pct","mean"),min=("degree_6_pct","min"),max=("degree_6_pct","max")).to_string())
def render(out,rows,hist,maps):
    os.environ.setdefault("MPLCONFIGDIR",str(out/".cache"/"mpl"));os.environ.setdefault("XDG_CACHE_HOME",str(out/".cache"))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family":"DejaVu Sans","svg.hashsalt":"dnalab-study-009","axes.spines.top":False,"axes.spines.right":False})
    dest=out/"figures";dest.mkdir(exist_ok=True)
    def save(fig,name):
        fig.savefig(dest/(name+".svg"),bbox_inches="tight",metadata={"Date":None});fig.savefig(dest/(name+".png"),dpi=160,bbox_inches="tight");plt.close(fig)
    fig,axs=plt.subplots(1,2,figsize=(11.8,4.8),layout="constrained")
    for ax,stage,title,color in zip(axs,("dWL","dWP"),("Larval wing · 15 images","Prepupal wing · 16 images"),("#127C7B","#BA642F")):
        for i,(th,depth) in enumerate([(1,1),(3,1),(5,1),(3,2)]):
            r=rows[(rows.stage==stage)&(rows.min_contact_px==th)&(rows.border_depth==depth)]
            offsets=np.linspace(-.12,.12,len(r))
            ax.scatter(i+offsets,r.degree_6_pct,color=color,s=25,alpha=.7)
            ax.plot([i-.18,i+.18],[r.degree_6_pct.mean()]*2,color="#28334a",lw=2)
        ax.set_xticks(range(4),["1 px\ndepth 1","3 px\ndepth 1","5 px\ndepth 1","3 px\ndepth 2"]);ax.set_ylabel("Six-neighbour cells (%)");ax.set_ylim(0,65);ax.set_title(title,loc="left",weight="bold");ax.grid(axis="y",alpha=.2)
    fig.suptitle("Binary-mask reconstructions · image-level contact and border sensitivity\nEach dot = one deposited image, not necessarily one organism",weight="bold",fontsize=14)
    save(fig,"contact-sensitivity")
    fig,axs=plt.subplots(1,2,figsize=(11.4,4.7),layout="constrained")
    for ax,stage,title,color in zip(axs,("dWL","dWP"),("Larval wing","Prepupal wing"),("#127C7B","#BA642F")):
        r=hist.query("min_contact_px==3 and border_depth==1 and stage==@stage")
        p=r.pivot(index="image",columns="degree",values="count").fillna(0).reindex(columns=range(int(hist.degree.min()),int(hist.degree.max())+1),fill_value=0)
        p=p.div(p.sum(axis=1),axis=0)*100
        for _,v in p.iterrows():ax.plot(p.columns,v,color=color,alpha=.22,lw=1)
        ax.plot(p.columns,p.mean(),color=color,lw=2.5,marker="o",label="equal-image mean")
        ax.set_ylim(0,65);ax.set_xticks(range(int(hist.degree.min()),int(hist.degree.max())+1));ax.set_xlabel("Inferred neighbour count");ax.set_ylabel("Retained cells (%)");ax.set_title(title,loc="left",weight="bold");ax.legend(frameon=False);ax.grid(alpha=.2)
    fig.suptitle("Actual segmented images · per-image degree distributions\n3-pixel contact criterion, one boundary layer removed",weight="bold",fontsize=14)
    save(fig,"degree-distributions")
    fig,axs=plt.subplots(1,2,figsize=(9.5,4.8),layout="constrained")
    for ax,stage in zip(axs,("dWL","dWP")):
        centers,g,keep,bad=maps[stage];nodes=sorted(set(g)-keep-bad)
        if nodes:
            xy=centers[np.array(nodes)-1];ax.scatter(xy[:,1],xy[:,0],s=7,color="#D4DAE1",label="excluded border")
        p=sorted(keep);xy=centers[np.array(p)-1];pts=ax.scatter(xy[:,1],xy[:,0],c=[len(g[i]) for i in p],s=15,cmap="viridis",vmin=2,vmax=10,linewidth=0)
        ax.set_aspect("equal");ax.invert_yaxis();ax.set_xlabel("x (pixels)");ax.set_ylabel("y (pixels)");ax.legend(frameon=False,fontsize=8);ax.set_title(f"{stage}1 · {len(p)} retained",loc="left",weight="bold")
    fig.colorbar(pts,ax=axs,label="Inferred degree",shrink=.75)
    fig.suptitle("Measured-interior centroid maps · independently reconstructed labels",weight="bold",fontsize=13)
    save(fig,"centroid-maps")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--offline",action="store_true");p.add_argument("--output",type=Path,default=HERE);p.add_argument("--cache",type=Path,default=HERE/".cache");a=p.parse_args();run(a.output,a.cache,a.offline)
