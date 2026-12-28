#!/usr/bin/env python3
"""Descriptive anatomical context audit. No gene targets or patient records."""
from pathlib import Path
import argparse,importlib.util,json,os,re
import numpy as np,pandas as pd
HERE=Path(__file__).resolve().parent
s=importlib.util.spec_from_file_location("host",HERE.parent/"014-hcv-host-fibrosis"/"analyze.py")
host=importlib.util.module_from_spec(s);s.loader.exec_module(host)
GROUPS={"Normal pancreas":("Normal","Pancreas"),"Primary PDAC":("Primary","Pancreas"),
        "Normal liver":("Normal","Liver"),"Liver metastasis":("Met","Liver"),
        "Normal lung":("Normal","Lung"),"Lung metastasis":("Met","Lung")}
def data(cache):
    x,h,_=host.read_matrix(cache/"gse71729.gz",{"!Sample_geo_accession","!Sample_title"})
    labels={k:[] for k in GROUPS};prefixes=[]
    for c,t in zip(x.columns,h["!Sample_title"]):
        m=re.fullmatch(r"(\d+)-(Primary|Normal|Met)-(.+)",t)
        if not m:continue
        prefixes.append(m[1])
        for k,pair in GROUPS.items():
            if m.groups()[1:]==pair:labels[k].append(c)
    assert len(prefixes)==340 and len(set(prefixes))==340
    assert [len(v) for v in labels.values()]==[46,145,27,25,19,8]
    return x.loc[:,[c for v in labels.values() for c in v]],labels
def scores(x,labels,panels,mode):
    genes=[g for gs in panels.values() for g in gs if g in x.index and x.loc[g].std()>0]
    z=x.loc[genes]
    if mode=="pooled":
        mu=z.mean(axis=1);sd=z.std(axis=1,ddof=1)
    else:
        # Equal weight for each site/status group, rather than the largest group dominating scale.
        mu=pd.concat([z[v].mean(axis=1) for v in labels.values()],axis=1).mean(axis=1)
        sd=np.sqrt(pd.concat([z[v].sub(mu,axis=0).pow(2).mean(axis=1) for v in labels.values()],axis=1).mean(axis=1))
    z=z.sub(mu,axis=0).div(sd,axis=0)
    return pd.DataFrame({k:z.loc[[g for g in v if g in z.index]].mean() for k,v in panels.items()}).T,{k:len([g for g in v if g in z.index]) for k,v in panels.items()}
def summarize(s,labels,counts,mode):
    rows=[];contr=[]
    for panel in s.index:
        arrays={k:s.loc[panel,v].to_numpy() for k,v in labels.items()}
        mean={k:v.mean() for k,v in arrays.items()}
        for k,v in arrays.items():rows.append((mode,panel,counts[panel],k,len(v),v.mean(),v.std(ddof=1),np.median(v)))
        for site in ("liver","lung"):
            met=site.capitalize()+" metastasis";normal="Normal "+site
            raw=mean[met]-mean["Primary PDAC"]
            ref=mean[normal]-mean["Normal pancreas"]
            sitecontrast=raw-ref
            # fixed-score leave-one-specimen-out across each of the four archive groups;
            # sample identities and subject independence are unknown, no inference.
            delta=[]
            for key,sign in [(met,1),("Primary PDAC",-1),(normal,-1),("Normal pancreas",1)]:
                v=arrays[key];delta.extend(sitecontrast+sign*((v.sum()-v)/(len(v)-1)-v.mean()))
            contr.append((mode,panel,site,raw,ref,mean[met]-mean[normal],mean["Primary PDAC"]-mean["Normal pancreas"],sitecontrast,min(delta),max(delta)))
    return pd.DataFrame(rows,columns=["scaling","panel","genes","group","samples","mean","sd","median"]),pd.DataFrame(contr,columns=["scaling","panel","site","met_minus_primary","local_normal_minus_normal_pancreas","met_minus_local_normal","primary_minus_normal_pancreas","context_difference","leave_one_out_min","leave_one_out_max"])
def run(out,offline):
    c=host.fetch(HERE,offline);x,labels=data(c);p=json.loads((HERE/"panels.json").read_text())
    a=[];b=[]
    for mode in ("pooled","equal_group"):
        v,n=scores(x,labels,p,mode);assert min(n.values())>=3
        q,r=summarize(v,labels,n,mode);a.append(q);b.append(r)
    q=pd.concat(a,ignore_index=True);r=pd.concat(b,ignore_index=True)
    d=out/"results";d.mkdir(exist_ok=True,parents=True);q.to_csv(d/"group-summaries.csv",index=False,float_format="%.10g");r.to_csv(d/"context-contrasts.csv",index=False,float_format="%.10g")
    render(out,q,r);print(q[q.scaling=="pooled"].to_string(index=False));print(r.to_string(index=False))
def render(out,q,r):
    os.environ.setdefault("MPLCONFIGDIR",str(out/".cache"/"mpl"));os.environ.setdefault("XDG_CACHE_HOME",str(out/".cache"))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family":"DejaVu Sans","svg.hashsalt":"dnalab-study-017","axes.spines.top":False,"axes.spines.right":False})
    d=out/"figures";d.mkdir(exist_ok=True)
    p=q[q.scaling=="pooled"];groups=list(p.group.unique());panels=list(p.panel.unique());m=p.pivot(index="panel",columns="group",values="mean").loc[panels,groups]
    fig,ax=plt.subplots(figsize=(10,4.5),layout="constrained")
    vmax=max(abs(m.to_numpy().min()),abs(m.to_numpy().max()));im=ax.imshow(m,vmin=-vmax,vmax=vmax,cmap="RdBu_r",aspect="auto")
    ax.set_xticks(range(len(groups)),groups,rotation=30,ha="right");ax.set_yticks(range(len(panels)),panels)
    for i in range(len(panels)):
        for j in range(len(groups)):
            v=m.iloc[i,j];ax.text(j,i,f"{v:+.2f}",ha="center",va="center",color="white" if abs(v)>vmax*.6 else "#152B42",fontsize=10)
    fig.colorbar(im,ax=ax,label="Mean standardized marker score");fig.suptitle("Site-context expression · archived tissue groups, not matched people",weight="bold",fontsize=13)
    fig.savefig(d/"site-context-map.svg",metadata={"Date":None},bbox_inches="tight");plt.close(fig)
    fig,axs=plt.subplots(1,2,figsize=(11.5,4.6),layout="constrained")
    for ax,site in zip(axs,("liver","lung")):
        z=r[(r.scaling=="pooled")&(r.site==site)]
        yy=np.arange(len(z))
        ax.barh(yy-.2,z.met_minus_primary,height=.19,label="Metastasis − primary",color="#127C7B")
        ax.barh(yy,z.local_normal_minus_normal_pancreas,height=.19,label="Local normal − normal pancreas",color="#A7AEB8")
        ax.barh(yy+.2,z.context_difference,height=.19,label="Difference of descriptive contrasts",color="#C45B32")
        ax.set_yticks(yy,panels,fontsize=9);ax.invert_yaxis();ax.axvline(0,color="#667085",lw=.8);ax.set_title(site.capitalize()+" specimen groups",loc="left",weight="bold");ax.set_xlabel("Mean marker score difference");ax.grid(axis="x",alpha=.2)
    axs[0].legend(frameon=False,fontsize=7,loc="lower left")
    fig.suptitle("Anatomical reference changes the contrast\nUnpaired groups; context contrast is not a causal adjustment",weight="bold",fontsize=13)
    fig.savefig(d/"reference-choice.svg",metadata={"Date":None},bbox_inches="tight");plt.close(fig)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--offline",action="store_true");p.add_argument("--output",type=Path,default=HERE);a=p.parse_args();run(a.output,a.offline)
