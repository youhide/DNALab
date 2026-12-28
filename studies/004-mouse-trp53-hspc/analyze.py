#!/usr/bin/env python3
"""Replicated public mouse HSPC gene expression analysis, no animal experiments."""
from __future__ import annotations
import argparse,csv,gzip,importlib.util,json,os,re,subprocess,tarfile,tempfile
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t as student_t
HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location("sog1_analysis",HERE.parent/"001-arabidopsis-sog1"/"analyze.py")
base=importlib.util.module_from_spec(spec);spec.loader.exec_module(base)
MARKERS=("Cdkn1a","Mdm2","Plk1","Aurkb","Rad51","Brca1")
GROUPS=(("WT","UT"),("WT","IR"),("p53KO","UT"),("p53KO","IR"))
def fetch(cache,offline):
    cache.mkdir(parents=True,exist_ok=True);out={}
    for name,s in json.loads((HERE/"inputs.json").read_text()).items():
        p=cache/name
        if not p.exists():
            if offline:raise ValueError("missing offline input "+name)
            with tempfile.NamedTemporaryFile(dir=cache,delete=False) as f: tmp=Path(f.name)
            try:
                subprocess.run(["curl","--fail","--silent","--show-error","--location","--retry","2","--max-time","300","--output",str(tmp),s["url"]],check=True)
                if base.digest(tmp)!=s["sha256"]:raise ValueError("unexpected checksum "+name)
                tmp.replace(p)
            finally:tmp.unlink(missing_ok=True)
        if base.digest(p)!=s["sha256"]:raise ValueError("unexpected checksum "+name)
        out[name]=p
    return out
def metadata(path):
    rows={}
    with gzip.open(path,"rt") as f:
        for line in f:
            if line.startswith("!Sample_"):
                r=next(csv.reader([line],delimiter="\t"));rows.setdefault(r[0],[]).append(r[1:])
    def one(k):
        [v]=rows[k]
        if len(v)!=12:raise ValueError("unexpected metadata count")
        return v
    ids=one("!Sample_geo_accession");titles=one("!Sample_title")
    if ids!=[f"GSM{i}" for i in range(5230717,5230729)] or set(one("!Sample_organism_ch1"))!={"Mus musculus"}:
        raise ValueError("unexpected dataset")
    design=[]
    for i,(a,title) in enumerate(zip(ids,titles,strict=True)):
        match=re.fullmatch(r"HSPC_(WT|p53KO)_(UT|IR)_rep([123])",title)
        if not match:raise ValueError("unexpected title")
        g,c,r=match.groups()
        annotations=dict(v.split(": ",1) for v in (row[i] for row in rows["!Sample_characteristics_ch1"]) if ": " in v)
        if annotations["genotype"]!=("wildtype" if g=="WT" else "Trp53 homozygous knockout") or (annotations["treatment"]=="untreated")!=(c=="UT"):
            raise ValueError("metadata conflict")
        if annotations["tissue"]!="Bone marrow":raise ValueError("unexpected tissue")
        design.append((a,g,c,int(r),title))
    md=pd.DataFrame(design,columns=["sample","genotype","condition","replicate","title"]).set_index("sample")
    if set(map(tuple,md[["genotype","condition","replicate"]].to_numpy()))!={(g,c,r) for g,c in GROUPS for r in (1,2,3)}:raise ValueError("incomplete design")
    return md
def counts_from_tar(path,md):
    values={}
    expected={f"{acc}_{row.title}_featureCounts_norRNA.txt.gz":acc for acc,row in md.iterrows()}
    with tarfile.open(path,"r") as tf:
        members=tf.getmembers()
        if len(members)!=12 or set(m.name for m in members)!=set(expected):raise ValueError("unexpected archive members")
        for m in members:
            if not m.isfile() or m.size>500000:raise ValueError("not expected small count file")
            with tf.extractfile(m) as src,gzip.GzipFile(fileobj=src) as f:
                # Do not extract archive files to disk or trust path names.
                x=pd.read_csv(f,sep="\t",usecols=["geneid","nreads"],index_col="geneid")
            if len(x)!=23366 or not x.index.is_unique:raise ValueError("invalid feature counts")
            values[expected[m.name]]=x.nreads
    out=pd.DataFrame(values).loc[:,md.index]
    if out.shape!=(23366,12) or not np.isfinite(out.to_numpy()).all():raise ValueError("mismatched gene IDs")
    return out
def summarize(log_values,md):
    means={};vars_over_n={}
    for g,c in GROUPS:
        x=log_values.loc[:,md.index[(md.genotype==g)&(md.condition==c)]]
        if x.shape[1]!=3:raise ValueError("requires three independent library replicates per group")
        means[g,c]=x.mean(axis=1)
        vars_over_n[g,c]=x.var(axis=1,ddof=1)/3
    # Effect differences in the same scale: interaction = WT response - null response.
    wt=means["WT","IR"]-means["WT","UT"];ko=means["p53KO","IR"]-means["p53KO","UT"]
    v=pd.DataFrame(vars_over_n)
    se=np.sqrt(v.sum(axis=1))
    df=(v.sum(axis=1)**2)/(v.pow(2).sum(axis=1)/2).replace(0,np.nan)
    margin=pd.Series(student_t.ppf(.975,df),index=df.index)*se
    return pd.DataFrame({"WT_response":wt,"KO_response":ko,"interaction_WT_minus_KO":wt-ko,
                         "approx_ci_low":wt-ko-margin,"approx_ci_high":wt-ko+margin})
def render(out,md,log_values,retained,markers):
    os.environ.setdefault("MPLCONFIGDIR",str(out/".cache"/"mpl"));os.environ.setdefault("XDG_CACHE_HOME",str(out/".cache"))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10,"axes.spines.top":False,"axes.spines.right":False,"svg.hashsalt":"dnalab-study-004"})
    figdir=out/"figures";figdir.mkdir(exist_ok=True)
    def save(fig,name):
        fig.savefig(figdir/(name+".svg"),bbox_inches="tight",metadata={"Date":None});fig.savefig(figdir/(name+".png"),dpi=160,bbox_inches="tight");plt.close(fig)
    fig,axs=plt.subplots(2,3,figsize=(12,6.3),layout="constrained")
    colors=["#81BEBC","#127C7B","#F0AA8E","#C45B32"];labels=["WT\nUT","WT\nIR","KO\nUT","KO\nIR"]
    for ax,gene in zip(axs.flat,MARKERS,strict=True):
        for i,((g,c),color) in enumerate(zip(GROUPS,colors)):
            vals=log_values.loc[gene,md.index[(md.genotype==g)&(md.condition==c)]].to_numpy()
            ax.scatter(i+np.array([-.08,0,.08]),vals,s=35,color=color,edgecolor="#ffffff",linewidth=.5)
            ax.plot([i-.18,i+.18],[vals.mean(),vals.mean()],color="#28334a",lw=2)
        ax.set_xticks(range(4),labels);ax.set_title(gene,loc="left",weight="bold");ax.set_ylabel("log₂(normalized counts + 1)");ax.grid(axis="y",alpha=.15)
    fig.suptitle("Mouse HSPC marker response · every deposited library replicate",fontsize=14,weight="bold")
    save(fig,"marker-replicates")
    fig,ax=plt.subplots(figsize=(8,4.4),layout="constrained")
    y=np.arange(len(markers))
    v=markers.interaction_WT_minus_KO.to_numpy()
    margin=np.array([v-markers.approx_ci_low,markers.approx_ci_high-v])
    ax.errorbar(v,y,xerr=margin,fmt="o",color="#127C7B",capsize=4)
    ax.set_yticks(y,markers.index);ax.invert_yaxis();ax.axvline(0,color="#a3aab4",lw=.8)
    ax.set_title("Within-study interaction contrast · WT minus KO response",loc="left",weight="bold")
    ax.set_xlabel("Difference of mean log₂ responses; unadjusted exploratory 95% intervals")
    ax.grid(axis="x",alpha=.2);save(fig,"interaction-contrasts")
    z=log_values.loc[retained].to_numpy().T;z-=z.mean(axis=0);u,s,_=np.linalg.svd(z,full_matrices=False);xy=u[:,:2]*s[:2];v=100*s*s/(s*s).sum()
    fig,ax=plt.subplots(figsize=(7,5),layout="constrained")
    for i,((g,c),color) in enumerate(zip(GROUPS,colors)):
        inds=np.flatnonzero((md.genotype==g)&(md.condition==c))
        ax.scatter(xy[inds,0],xy[inds,1],s=55,color=color,label=labels[i].replace("\n"," "))
        for j in inds:ax.annotate(str(md.replicate.iloc[j]),xy[j],fontsize=8,xytext=(4,4),textcoords="offset points")
    ax.set_title("Sample structure · exploratory PCA",loc="left",weight="bold")
    ax.set_xlabel(f"PC1 ({v[0]:.1f}% variance)");ax.set_ylabel(f"PC2 ({v[1]:.1f}% variance)")
    ax.legend(frameon=False);ax.grid(alpha=.15);save(fig,"sample-pca")
    return [float(x) for x in v[:2]]
def run(cache,out,offline=False):
    p=fetch(cache,offline);md=metadata(p["metadata.txt.gz"]);m=counts_from_tar(p["counts.tar"],md)
    norm,factors,positive=base.normalize(m)
    # Match paper expression inclusion threshold; not DE method.
    cpm=m.div(m.sum(),axis=1)*1e6;retained=(cpm>=5).sum(axis=1)>=3
    log_values=np.log2(norm+1); summary=summarize(log_values,md); markers=summary.loc[list(MARKERS)]
    out.mkdir(exist_ok=True,parents=True);res=out/"results";res.mkdir(exist_ok=True)
    markers.to_csv(res/"marker-contrasts.csv",index_label="gene",float_format="%.8g")
    log_values.loc[list(MARKERS)].to_csv(res/"marker-samples.csv",index_label="gene",float_format="%.8g")
    md.drop(columns="title").assign(library_count=m.sum(),size_factor=factors).to_csv(res/"sample-qc.csv",float_format="%.8g")
    counts={g:int((summary.loc[retained,g].abs()>=1).sum()) for g in ("WT_response","KO_response")}
    report={"samples":12,"genes":len(m),"retained_genes":int(retained.sum()),"genes_positive_all_samples":positive,
            "library_range":[int(m.sum().min()),int(m.sum().max())],"descriptive_twofold_counts":counts,
            "pca_variance_percent":render(out,md,log_values,retained,markers)}
    (res/"summary.json").write_text(json.dumps(report,indent=2)+"\n");print(json.dumps(report,indent=2))
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--cache",type=Path,default=HERE/".cache");p.add_argument("--output",type=Path,default=HERE);p.add_argument("--offline",action="store_true");a=p.parse_args();run(a.cache,a.output,a.offline)
