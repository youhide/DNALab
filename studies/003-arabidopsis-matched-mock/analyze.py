#!/usr/bin/env python3
"""Public processed-count analysis with time-matched mock controls."""
from __future__ import annotations
import argparse, csv, gzip, hashlib, importlib.util, json, os, re, subprocess, tempfile
from pathlib import Path
import numpy as np
import pandas as pd
HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location("sog1_analysis",HERE.parent/"001-arabidopsis-sog1"/"analyze.py")
base=importlib.util.module_from_spec(spec);spec.loader.exec_module(base)
MARKERS=base.MARKERS;GROUPS=base.GROUPS
TIMES={"20min":20,"1h30min":90,"3h":180,"6h":360,"12h":720,"24h":1440}
def fetch(cache,offline):
    cache.mkdir(parents=True,exist_ok=True)
    out={}
    for name,s in json.loads((HERE/"inputs.json").read_text()).items():
        p=cache/name
        if not p.exists():
            if offline:raise ValueError("missing offline input "+name)
            with tempfile.NamedTemporaryFile(dir=cache,delete=False) as f: t=Path(f.name)
            try:
                subprocess.run(["curl","--fail","--silent","--show-error","--location","--retry","2","--max-time","180","--output",str(t),s["url"]],check=True)
                if base.digest(t)!=s["sha256"]:raise ValueError("unexpected checksum "+name)
                t.replace(p)
            finally:t.unlink(missing_ok=True)
        if base.digest(p)!=s["sha256"]:raise ValueError("unexpected checksum "+name)
        if "published_md5" in s and base.digest(p,"md5")!=s["published_md5"]:raise ValueError("unexpected published MD5")
        out[name]=p
    c=pd.read_csv(out["nasa_checksums.tsv"],sep="\t",header=None,dtype=str)
    if c.loc[c[0]=="STAR_Unnormalized_Counts_GLbulkRNAseq.csv",1].tolist()!=["832cde9f0c96552ba6ab7bde85d8ab86"]:
        raise ValueError("published checksum mismatch")
    return out

def metadata(path):
    rows={}
    with gzip.open(path,"rt") as f:
        for l in f:
            if l.startswith("!Sample_"):
                r=next(csv.reader([l],delimiter="\t"));rows.setdefault(r[0],[]).append(r[1:])
    def one(k):
        [values]=rows[k]
        if len(values)!=48:raise ValueError("wrong sample count")
        return values
    ids=one("!Sample_geo_accession");titles=one("!Sample_title");org=one("!Sample_organism_ch1")
    if set(org)!={"Arabidopsis thaliana"} or len(set(ids))!=48:raise ValueError("invalid dataset")
    design=[]
    for i,(a,title) in enumerate(zip(ids,titles,strict=True)):
        match=re.fullmatch(r"gIR_vs_mock_DREMmodel_(wt|sog1-1)_rep([12])_(.+)_([+-]y)",title)
        if not match:raise ValueError("unexpected sample title")
        g,r,t,tx=match.groups()
        annotations=dict(v.split(": ",1) for v in (row[i] for row in rows["!Sample_characteristics_ch1"]) if ": " in v)
        if annotations["genotype"]!=("wild-type" if g=="wt" else "sog1-1") or annotations["time after ir"]!=t:
            raise ValueError("metadata conflict")
        if (tx=="-y")!=(annotations["treatment"]=="mock"):raise ValueError("treatment conflict")
        design.append((a,g,int(r),TIMES[t],tx))
    md=pd.DataFrame(design,columns=["sample","genotype","replicate","minute","condition"]).set_index("sample")
    expected={(g,r,t,c) for g in GROUPS for r in (1,2) for t in TIMES.values() for c in ("+y","-y")}
    if set(map(tuple,md.to_numpy()))!=expected:raise ValueError("incomplete design")
    return md

def effects(normalized,md,pseudo=1):
    result={}
    for g in GROUPS:
        for t in TIMES.values():
            means=[]
            for tx in ("+y","-y"):
                cols=md.index[(md.genotype==g)&(md.minute==t)&(md.condition==tx)]
                means.append(normalized.loc[:,cols].mean(axis=1))
            result[g,t]=np.log2((means[0]+pseudo)/(means[1]+pseudo))
    return pd.DataFrame(result)

def render(out,summary,markers,retained):
    os.environ.setdefault("MPLCONFIGDIR",str(out/".cache"/"mpl"))
    os.environ.setdefault("XDG_CACHE_HOME",str(out/".cache"))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10,"axes.spines.top":False,"axes.spines.right":False,"svg.hashsalt":"dnalab-study-003"})
    xs=np.arange(len(TIMES));labels=["20m","90m","3h","6h","12h","24h"]
    colors={"wt":"#127C7B","sog1-1":"#C45B32"}
    figdir=out/"figures";figdir.mkdir(exist_ok=True)
    def save(fig,name):
        fig.savefig(figdir/(name+".svg"),bbox_inches="tight",metadata={"Date":None})
        fig.savefig(figdir/(name+".png"),dpi=160,bbox_inches="tight");plt.close(fig)
    fig,axs=plt.subplots(2,2,figsize=(9.6,6.2),sharex=True,layout="constrained")
    fig.suptitle("Time-matched irradiated vs mock controls · public RNA-seq",fontsize=14,weight="bold")
    for ax,(gid,name) in zip(axs.flat,MARKERS.items(),strict=True):
        ax.set_title(name+" · "+gid,loc="left",weight="bold")
        if not markers.loc[markers.gene_id==gid,"detected"].any():
            ax.text(.5,.5,"No assigned counts in 48 samples\nEffect not estimable",ha="center",va="center",transform=ax.transAxes,color="#667085");ax.set_yticks([])
        else:
            for g in GROUPS:
                m=markers[(markers.gene_id==gid)&(markers.genotype==g)]
                ax.plot(xs,m.log2_effect,marker="o",lw=2,label=g,color=colors[g])
            ax.set_ylabel("log₂ irradiated / mock");ax.axhline(0,color="#a3aab4",lw=.7);ax.grid(axis="y",alpha=.2)
        ax.set_xticks(xs,labels)
    axs[0,0].legend(frameon=False)
    fig.supxlabel("Sampling time (categorical spacing); two-sample means in each condition")
    save(fig,"matched-marker-response")
    fig,ax=plt.subplots(figsize=(9,4.2),layout="constrained")
    for g in GROUPS:
        m=summary[(summary.genotype==g)&(summary.pseudocount==1)]
        ax.plot(xs,m.twofold_count,color=colors[g],marker="o",lw=2,label=g)
    ax.set_title("Six-hour pattern differs in the matched-control dataset",loc="left",weight="bold")
    ax.set_xticks(xs,labels);ax.set_ylabel("Genes with |log₂ effect| ≥ 1")
    ax.set_xlabel(f"{retained:,} retained genes · descriptive, not significance")
    ax.legend(frameon=False);ax.grid(axis="y",alpha=.2);save(fig,"matched-global-response")
def run(cache,out,offline=False):
    p=fetch(cache,offline);md=metadata(p["metadata.txt.gz"])
    counts=pd.read_csv(p["counts.csv"],index_col=0)
    if counts.shape!=(32833,48) or set(counts.columns)!=set(md.index):raise ValueError("matrix mismatch")
    counts=counts.loc[:,md.index];norm,factors,positive=base.normalize(counts)
    retained=(counts>=10).sum(axis=1)>=2
    s=[];markers=[]
    for pseudo in (.5,1,2):
        e=effects(norm,md,pseudo)
        for (g,t),v in e.items():
            s.append((g,t,pseudo,int((abs(v[retained])>=1).sum()),float(abs(v[retained]).mean())))
    e=effects(norm,md)
    for gid,name in MARKERS.items():
        detected=counts.loc[gid].sum()>0
        for (g,t),v in e.items():
            markers.append((gid,name,g,t,detected,float(v[gid]) if detected else np.nan))
    s=pd.DataFrame(s,columns=["genotype","minute","pseudocount","twofold_count","mean_absolute_log2_effect"])
    markers=pd.DataFrame(markers,columns=["gene_id","marker","genotype","minute","detected","log2_effect"])
    out.mkdir(exist_ok=True,parents=True);res=out/"results";res.mkdir(exist_ok=True)
    s.to_csv(res/"global-response.csv",index=False,float_format="%.8g")
    markers.to_csv(res/"marker-effects.csv",index=False,float_format="%.8g")
    md.assign(library_count=counts.sum(),size_factor=factors).to_csv(res/"sample-qc.csv",float_format="%.8g")
    report={"samples":48,"genes":len(counts),"retained_genes":int(retained.sum()),"positive_all_samples":positive,
            "library_range":[int(counts.sum().min()),int(counts.sum().max())],"size_factor_range":[float(factors.min()),float(factors.max())]}
    (res/"summary.json").write_text(json.dumps(report,indent=2)+"\n")
    render(out,s,markers,int(retained.sum()))
    print(json.dumps(report,indent=2))
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--cache",type=Path,default=HERE/".cache");p.add_argument("--output",type=Path,default=HERE);p.add_argument("--offline",action="store_true");a=p.parse_args()
    run(a.cache,a.output,a.offline)
