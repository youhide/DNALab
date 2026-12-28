#!/usr/bin/env python3
"""Negative binomial interaction estimates in the two replicated public datasets."""
from pathlib import Path
import argparse, importlib.util, json, os
import numpy as np
import pandas as pd
HERE=Path(__file__).resolve().parent
os.environ.setdefault("MPLCONFIGDIR",str(HERE/".cache"/"mpl"))
os.environ.setdefault("XDG_CACHE_HOME",str(HERE/".cache"))
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
def module(name,folder):
    s=importlib.util.spec_from_file_location(name,HERE.parent/folder/"analyze.py")
    m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
def load_data(kind,offline):
    if kind=="mouse":
        m=module("mouse","004-mouse-trp53-hspc")
        p=m.fetch(m.HERE/".cache",offline);md=m.metadata(p["metadata.txt.gz"]);counts=m.counts_from_tar(p["counts.tar"],md)
        control,treated,mutant="UT","IR","p53KO";wt="WT"
        markers={i:i for i in m.MARKERS}
    else:
        m=module("plant","003-arabidopsis-matched-mock")
        p=m.fetch(m.HERE/".cache",offline);md=m.metadata(p["metadata.txt.gz"]);md=md.loc[md.minute==90]
        counts=pd.read_csv(p["counts.csv"],index_col=0).loc[:,md.index]
        control,treated,mutant,wt="-y","+y","sog1-1","wt";markers=m.MARKERS
    md=pd.DataFrame({"genotype":pd.Categorical(md.genotype.map({wt:"WT",mutant:"mutant"}),categories=["WT","mutant"]),
                     "condition":pd.Categorical(md.condition.map({control:"control",treated:"treated"}),categories=["control","treated"])},index=md.index)
    return counts,md,markers
def contrast_vector(matrix,md):
    rows={}
    for g in ("WT","mutant"):
        for c in ("control","treated"):
            x=matrix.loc[(md.genotype==g)&(md.condition==c)].to_numpy()
            if len(x)<2 or not (x==x[0]).all():raise ValueError("unexpected design")
            rows[g,c]=x[0]
    return rows["WT","treated"]-rows["WT","control"]-rows["mutant","treated"]+rows["mutant","control"]
def fit(counts,md,threshold,minlibs,kind):
    values=counts.to_numpy()
    if not np.isfinite(values).all() or (values<0).any() or (values!=np.floor(values)).any():raise ValueError("counts must be nonnegative integers")
    if not counts.columns.equals(md.index):raise ValueError("count/metadata alignment mismatch")
    if kind=="mouse": retained=(counts.div(counts.sum(axis=0),axis=1)*1e6>=threshold).sum(axis=1)>=minlibs
    else:retained=(counts>=threshold).sum(axis=1)>=minlibs
    dds=DeseqDataSet(counts=counts.loc[retained].T.astype(int),metadata=md,design="~genotype + condition + genotype:condition",refit_cooks=True,n_cpus=1)
    dds.deseq2()
    matrix=dds.obsm["design_matrix"]
    vec=contrast_vector(matrix,md);print(matrix.columns,vec,flush=True)
    stats=DeseqStats(dds,contrast=vec,alpha=.05,n_cpus=1)
    stats.summary()
    result=stats.results_df.copy()
    return result,{"fit_genes":len(result),"valid_p":int(result.pvalue.notna().sum()),"valid_bh":int(result.padj.notna().sum()),"bh_05":int((result.padj<.05).sum()),"design_columns":list(matrix.columns),"contrast":vec.tolist(),"threshold":threshold,"min_libraries":minlibs}
def run(out,offline,kinds):
    res=out/"results";res.mkdir(parents=True,exist_ok=True)
    summaries={};tables=[]
    for kind in kinds:
        counts,md,markers=load_data(kind,offline)
        for name,t in (("primary",5 if kind=="mouse" else 10),("strict",10 if kind=="mouse" else 20)):
            r,s=fit(counts,md,t,3 if kind=="mouse" else 2,kind);summaries[kind+"_"+name]=s
            r=r.reindex(markers).assign(marker=list(markers.values()),dataset=kind,filter=name)
            tables.append(r)
    report=pd.concat(tables)
    report.to_csv(res/"marker-model.csv",index_label="gene_id",float_format="%.8g")
    from render import render
    render(out,report)
    (res/"summary.json").write_text(json.dumps(summaries,indent=2)+"\n")
    print(report.to_string(),json.dumps(summaries,indent=2),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--offline",action="store_true");p.add_argument("--output",type=Path,default=HERE);p.add_argument("--dataset",choices=["mouse","plant","both"],default="both");a=p.parse_args()
    run(a.output,a.offline,["mouse","plant"] if a.dataset=="both" else [a.dataset])
