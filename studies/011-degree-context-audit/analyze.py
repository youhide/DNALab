#!/usr/bin/env python3
"""Audit dependence of degree assortativity on degree context and crop selection."""
from pathlib import Path
import argparse,importlib.util,math,os
import numpy as np,pandas as pd
HERE=Path(__file__).resolve().parent
def module(name,folder):
    s=importlib.util.spec_from_file_location(name,HERE.parent/folder/"analyze.py");m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
def compare(g,keep):
    # The edge set is identical in both calculations. Only the definition of
    # endpoint degree changes: original graph versus induced retained graph.
    edges=sorted((u,v) for u in keep for v in g[u]&keep if u<v)
    if not edges:return (len(keep),0,*([math.nan]*10))
    full={u:len(g[u]) for u in keep}
    internal={u:len(g[u]&keep) for u in keep}
    def corr(degree):
        z=np.array([(degree[u],degree[v]) for u,v in edges],dtype=float)
        m=z.mean();den=(z*z).mean()-m*m
        return (np.prod(z,axis=1).mean()-m*m)/den if den>1e-12 else math.nan
    a,b=corr(full),corr(internal)
    # Symmetrize endpoint orientation; expand Cov(Du-Lu,Dv-Lv) exactly.
    d=np.array([(full[u],full[v]) for u,v in edges],dtype=float)
    f=np.array([(internal[u],internal[v]) for u,v in edges],dtype=float)
    d=np.vstack([d,d[:,::-1]]);f=np.vstack([f,f[:,::-1]]);loss=d-f
    def cov(x,y):return float(np.mean((x-x.mean())*(y-y.mean())))
    cov_full=cov(d[:,0],d[:,1]);cov_loss=cov(loss[:,0],loss[:,1])
    cross=cov(d[:,0],loss[:,1])+cov(loss[:,0],d[:,1])
    cov_induced=cov(f[:,0],f[:,1]);residual=cov_induced-(cov_full+cov_loss-cross)
    if abs(residual)>1e-9:raise ValueError("covariance decomposition mismatch")
    return len(keep),len(edges),a,b,b-a,float(loss.mean()),cov_full,cov_loss,cross,cov_induced,residual, float(np.mean(loss>0))
def analyze(out,offline):
    an=module("animal","009-animal-epithelial-adjacency");pl=module("plant","008-pavement-cell-adjacency");nu=module("null","010-degree-preserving-baseline")
    rows=[]
    def append(group,image,threshold,depth,scope,g,keep):
        rows.append((group,image,threshold,depth,scope,*compare(g,keep)))
    for stage,i,a,_ in an.masks(an.fetch(an.HERE/".cache",offline)):
        lab,_,contacts,bad,_,_=an.infer(a);n=int(lab.max());g1=an.graph_from_contacts(contacts,n,1)
        for threshold in (1,3,5):
            g=an.graph_from_contacts(contacts,n,threshold)
            for depth in (1,2):
                keep=an.retained(g1,bad,depth)
                append(stage,f"{stage}{i}",threshold,depth,"all_interior",g,keep)
                if threshold==3 and depth==1:
                    groups=nu.components(nu.induced(g,keep));append(stage,f"{stage}{i}",threshold,depth,"largest_component",g,groups[0])
    manifest,files=pl.fetch(pl.HERE/".cache",offline)
    for name,s in manifest.items():
        if s["kind"]!="adjacency" or s["stage"]!="last":continue
        _,raw=pl.read_graph(files[name]);g={u:ns-{0} for u,ns in raw.items() if u}
        for depth in (1,2):
            keep=pl.interior(raw,depth)
            append("Arabidopsis",s["leaf"]+"-"+s["frame"],0,depth,"all_interior",g,keep)
            if depth==1:
                groups=nu.components(nu.induced(g,keep));append("Arabidopsis",s["leaf"]+"-"+s["frame"],0,depth,"largest_component",g,groups[0])
    r=pd.DataFrame(rows,columns=["group","image","min_contact_px","border_depth","scope","nodes","edges","full_degree_r","induced_degree_r","difference","mean_endpoint_loss","full_covariance","lost_degree_covariance","cross_covariance_sum","induced_covariance","decomposition_residual","endpoints_with_loss_fraction"])
    r["evaluation_set"]=np.where(r.image.eq("dWL1"),"illustrative",np.where(r.group.eq("dWL"),"other_larval",np.where(r.group.eq("dWP"),"prepupal","plant")))
    r["negative_to_positive"]=(r.full_degree_r<0)&(r.induced_degree_r>0)
    r["positive_difference"]=r.difference>0
    res=out/"results";res.mkdir(exist_ok=True,parents=True);r.to_csv(res/"degree-context.csv",index=False,float_format="%.10g")
    primary=r[((r.group=="Arabidopsis")&(r.min_contact_px==0)|(r.group!="Arabidopsis")&(r.min_contact_px==3))&(r.border_depth==1)&(r.scope=="largest_component")].copy()
    agg=primary.groupby("evaluation_set").agg(graphs=("image","size"),mean_full=("full_degree_r","mean"),mean_induced=("induced_degree_r","mean"),median_difference=("difference","median"),positive_differences=("positive_difference","sum"),sign_flips=("negative_to_positive","sum"))
    agg.to_csv(res/"primary-summary.csv",float_format="%.10g")
    render(out,r,primary);print(agg.to_string());print(primary[["image","full_degree_r","induced_degree_r","difference"]].to_string(index=False))
def render(out,r,p):
    os.environ.setdefault("MPLCONFIGDIR",str(out/".cache"/"mpl"));os.environ.setdefault("XDG_CACHE_HOME",str(out/".cache"))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family":"DejaVu Sans","svg.hashsalt":"dnalab-study-011","axes.spines.top":False,"axes.spines.right":False})
    dest=out/"figures";dest.mkdir(exist_ok=True)
    def save(fig,name):
        fig.savefig(dest/(name+".svg"),bbox_inches="tight",metadata={"Date":None});fig.savefig(dest/(name+".png"),dpi=160,bbox_inches="tight");plt.close(fig)
    fig,axs=plt.subplots(1,2,figsize=(11.7,4.9),layout="constrained")
    for group,name,color in [("dWL","Larval wing","#127C7B"),("dWP","Prepupal wing","#BA642F"),("Arabidopsis","Arabidopsis","#6374AA")]:
        q=p[p.group==group]
        axs[0].scatter(q.full_degree_r,q.induced_degree_r,color=color,label=name,s=40,alpha=.8)
    lim=max(.35,float(np.nanmax(np.abs(p[["full_degree_r","induced_degree_r"]].to_numpy())))+.03)
    axs[0].plot([-lim,lim],[-lim,lim],ls="--",lw=1,color="#98A2B3",label="no change")
    axs[0].axvline(0,color="#C4CBD4",lw=1);axs[0].axhline(0,color="#C4CBD4",lw=1);axs[0].set_xlim(-lim,lim);axs[0].set_ylim(-lim,lim)
    axs[0].set_xlabel("Endpoint degree in original graph");axs[0].set_ylabel("Endpoint degree in retained component");axs[0].set_title("Same edges, two degree definitions",loc="left",weight="bold");axs[0].legend(frameon=False,fontsize=8)
    q=r.query("scope=='all_interior'")
    cases=[("dWL",1,1),("dWL",3,1),("dWL",5,1),("dWL",3,2),("dWP",1,1),("dWP",3,1),("dWP",5,1),("dWP",3,2),("Arabidopsis",0,1),("Arabidopsis",0,2)]
    for i,(group,threshold,depth) in enumerate(cases):
        z=q[(q.group==group)&(q.min_contact_px==threshold)&(q.border_depth==depth)]
        ar=z.difference.dropna();color={"dWL":"#127C7B","dWP":"#BA642F","Arabidopsis":"#6374AA"}[group]
        axs[1].scatter(i+np.linspace(-.12,.12,len(ar)),ar,color=color,s=22,alpha=.65)
        axs[1].plot([i-.18,i+.18],[ar.median()]*2,color="#28334A",lw=1.6)
    axs[1].set_xticks(range(len(cases)),[f"{a}\n{b}px d{c}" if b else f"Plant\nd{c}" for a,b,c in cases],rotation=35,ha="right")
    axs[1].axhline(0,color="#667085",lw=1);axs[1].set_ylabel("Induced minus original correlation");axs[1].set_title("Sensitivity · all retained components",loc="left",weight="bold");axs[1].grid(axis="y",alpha=.2)
    fig.suptitle("Exploratory audit · degree context can change apparent assortativity\nOne dot per source image or leaf, not independent cell observations",weight="bold",fontsize=13)
    save(fig,"degree-context")
    fig,axs=plt.subplots(1,2,figsize=(11.5,4.6),layout="constrained")
    for i,(group,label,color) in enumerate([("dWL","Larval wing","#127C7B"),("dWP","Prepupal wing","#BA642F"),("Arabidopsis","Arabidopsis","#6374AA")]):
        q=p[p.group==group]
        vals=[q.full_covariance.mean(),q.lost_degree_covariance.mean(),-q.cross_covariance_sum.mean(),q.induced_covariance.mean()]
        axs[0].bar(np.arange(4)+(i-1)*.24,vals,.22,color=color,label=label)
        axs[1].scatter(q.mean_endpoint_loss,q.difference,color=color,label=label,s=44,alpha=.8)
    axs[0].set_xticks(range(4),["Original\ncovariance","Dropped-degree\ncovariance","Minus cross\ncovariances","Induced\ncovariance"])
    axs[0].axhline(0,color="#667085",lw=.8);axs[0].set_ylabel("Equal-graph mean covariance");axs[0].set_title("Exact covariance identity · first three sum to fourth",loc="left",weight="bold",fontsize=11);axs[0].legend(frameon=False,fontsize=8);axs[0].grid(axis="y",alpha=.2)
    axs[1].set_xlabel("Mean dropped neighbours per edge endpoint");axs[1].set_ylabel("Induced minus original correlation");axs[1].set_title("Observed shift versus lost degree",loc="left",weight="bold",fontsize=11);axs[1].legend(frameon=False,fontsize=8);axs[1].grid(alpha=.2)
    fig.suptitle("Why the apparent correlation changes · same edge set, exact arithmetic",weight="bold",fontsize=13)
    save(fig,"covariance-decomposition")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--offline",action="store_true");p.add_argument("--output",type=Path,default=HERE);a=p.parse_args();analyze(a.output,a.offline)
