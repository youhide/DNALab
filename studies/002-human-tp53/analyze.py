#!/usr/bin/env python3
"""Descriptive analysis of published cell-line microarray ratios (GSE13886)."""
from __future__ import annotations
import argparse,csv,gzip,hashlib,json,os,re,subprocess,tempfile
from pathlib import Path
import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent
MARKERS={"CDKN1A":"1026","MDM2":"4193","PLK1":"5347","AURKB":"9212","RAD51":"5888","BRCA1":"672"}
# Three backgrounds contain an explicit WT and null (DLD-1 has a different panel).
PAIRS={"HCT116":("GSM349751","GSM349753"),"RKO":("GSM349756","GSM349758"),"SW48":("GSM349761","GSM349763")}

def hash_file(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()

def fetch(cache,offline):
    cache.mkdir(parents=True,exist_ok=True)
    result={}
    for name,spec in json.loads((HERE/"inputs.json").read_text()).items():
        path=cache/name
        if not path.exists():
            if offline: raise ValueError(f"missing offline input {name}")
            with tempfile.NamedTemporaryFile(dir=cache,delete=False) as tmp: temp=Path(tmp.name)
            try:
                subprocess.run(["curl","--fail","--silent","--show-error","--location","--retry","2",
                                "--max-time","300","--output",str(temp),spec["url"]],check=True)
                if hash_file(temp)!=spec["sha256"]: raise ValueError(f"unexpected checksum: {name}")
                temp.replace(path)
            finally: temp.unlink(missing_ok=True)
        if hash_file(path)!=spec["sha256"]: raise ValueError(f"unexpected checksum: {name}")
        result[name]=path
    return result

def load_expression(path):
    fields={}
    with gzip.open(path,"rt") as f:
        for line in f:
            if line.strip()=="!series_matrix_table_begin": break
            if line.startswith(("!Sample_geo_accession","!Sample_characteristics_ch1","!Sample_organism_ch1","!Sample_source_name_ch1")):
                row=next(csv.reader([line],delimiter="\t"))
                if row[0] in fields: raise ValueError("duplicate sample metadata field")
                fields[row[0]]=row[1:]
        matrix=pd.read_csv(f,sep="\t",comment="!",index_col=0)
    ids=fields["!Sample_geo_accession"]
    expected=[f"GSM{i}" for i in range(349751,349764)]
    if ids!=expected or matrix.columns.tolist()!=ids or matrix.shape!=(45015,13) or not matrix.index.is_unique:
        raise ValueError("unexpected matrix shape or sample IDs")
    if set(fields["!Sample_organism_ch1"])!={"Homo sapiens"} or not np.isfinite(matrix.to_numpy()).all():
        raise ValueError("unexpected organism or nonfinite data")
    md=[]
    for acc,annotation,source in zip(ids,fields["!Sample_characteristics_ch1"],fields["!Sample_source_name_ch1"],strict=True):
        match=re.fullmatch(r"Cell Line: (.+), p53 status: (.+), Treatment: .+",annotation)
        if not match or "24 hours" not in source: raise ValueError("unexpected sample metadata")
        line,status=match.groups()
        md.append((acc,line,status))
    md=pd.DataFrame(md,columns=["sample","cell_line","status"]).set_index("sample")
    for line,(wt,null) in PAIRS.items():
        if md.loc[wt].tolist()!=[line,"+/+"] or md.loc[null].tolist()!=[line,"-/-"]:
            raise ValueError("mismatched within-line pair")
    return matrix,md

def load_annotation(path):
    with gzip.open(path,"rt") as f:
        for line in f:
            if line.strip()=="!platform_table_begin": break
        # Only identifiers: no platform probe sequences or patient information are used.
        a=pd.read_csv(f,sep="\t",comment="!",usecols=["ID","Gene symbol","Gene ID"],dtype=str,keep_default_na=False)
    if len(a)!=45220 or not a.ID.is_unique:
        raise ValueError("Unexpected platform annotation")
    a["ID"]=a.ID.astype(int)
    # Keep only single unambiguous Entrez IDs and single annotated symbols.
    valid=a["Gene ID"].str.fullmatch(r"\d+") & a["Gene symbol"].str.fullmatch(r"[A-Za-z0-9_.-]+")
    return a.loc[valid].set_index("ID")

def collapse(matrix,a):
    joined=matrix.join(a,how="inner")
    grouped=joined.groupby("Gene ID",sort=True)
    values=grouped[matrix.columns.tolist()].median()
    n=grouped.size()
    # Annotation symbol may disagree within an Entrez group; never silently label it.
    symbols=grouped["Gene symbol"].agg(lambda x: x.iloc[0] if x.nunique()==1 else "")
    return values,n,symbols,joined

def differences(values):
    return pd.DataFrame({line:values[null]-values[wt] for line,(wt,null) in PAIRS.items()})

def render(out,md,marker,delta):
    os.environ.setdefault("MPLCONFIGDIR",str(out/".cache"/"mpl"))
    os.environ.setdefault("XDG_CACHE_HOME",str(out/".cache"))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import TwoSlopeNorm
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10,
                        "axes.spines.top":False,"axes.spines.right":False,"svg.hashsalt":"dnalab-study-002"})
    figs=out/"figures";figs.mkdir(exist_ok=True)
    def save(fig,name):
        fig.savefig(figs/(name+".svg"),bbox_inches="tight",metadata={"Date":None})
        fig.savefig(figs/(name+".png"),dpi=160,bbox_inches="tight")
        plt.close(fig)
    pivot=marker.pivot(index="marker",columns="sample",values="log2_ratio").loc[list(MARKERS),md.index]
    fig,ax=plt.subplots(figsize=(12,4.2),layout="constrained")
    im=ax.imshow(pivot,cmap="RdBu_r",norm=TwoSlopeNorm(vmin=-2.7,vcenter=0,vmax=2.7),aspect="auto")
    for i in range(len(pivot)):
        for j in range(len(md)):
            val=pivot.iloc[i,j]
            ax.text(j,i,f"{val:+.2f}",ha="center",va="center",fontsize=8,color="white" if abs(val)>1.5 else "#172034")
    ax.set_xticks(range(len(md)),[f"{row.cell_line}\n{row.status}" for row in md.itertuples()],rotation=30,ha="right")
    ax.set_yticks(range(len(pivot)),pivot.index)
    ax.set_title("Human cell-line DNA damage response · 13 deposited microarrays",loc="left",fontsize=14,weight="bold")
    fig.colorbar(im,ax=ax,label="log₂ irradiated / unirradiated",shrink=.85)
    save(fig,"marker-panel")
    selected=delta.loc[list(MARKERS.values())].copy();selected.index=list(MARKERS)
    fig,ax=plt.subplots(figsize=(8,4.4),layout="constrained")
    xs=np.arange(len(selected));colors=["#127C7B","#C45B32","#5366AC"]
    for i,(line,color) in enumerate(zip(PAIRS,colors)):
        ax.scatter(xs+(i-1)*.18,selected[line],s=45,label=line,color=color)
    ax.axhline(0,color="#9ca3af",lw=.8)
    ax.set_xticks(xs,selected.index);ax.set_ylabel("null response − WT response (log₂ units)")
    ax.set_title("Within-cell-line contrasts · TP53-null versus WT",loc="left",weight="bold")
    ax.legend(frameon=False,ncol=3);ax.grid(axis="y",alpha=.2)
    ax.set_xlabel("Each point represents one array contrast; not a confidence interval")
    save(fig,"within-line-contrasts")

def run(cache,out,offline=False):
    p=fetch(cache,offline); x,md=load_expression(p["expression.txt.gz"])
    a=load_annotation(p["annotation.txt.gz"]); values,n,symbols,probes=collapse(x,a)
    delta=differences(values)
    markers=[]
    for symbol,gid in MARKERS.items():
        if symbols.loc[gid]!=symbol: raise ValueError(f"ambiguous marker annotation: {symbol}")
        for sample in md.index:
            markers.append((symbol,gid,sample,int(n.loc[gid]),float(values.loc[gid,sample])))
    marker=pd.DataFrame(markers,columns=["marker","gene_id","sample","features","log2_ratio"])
    out.mkdir(parents=True,exist_ok=True);res=out/"results";res.mkdir(exist_ok=True)
    marker.to_csv(res/"marker-ratios.csv",index=False,float_format="%.8g")
    md.to_csv(res/"samples.csv")
    selected=delta.loc[list(MARKERS.values())].copy();selected.insert(0,"marker",list(MARKERS))
    selected.to_csv(res/"within-line-contrasts.csv",index_label="gene_id",float_format="%.8g")
    report={"arrays":len(md),"matrix_features":len(x),"unambiguous_annotated_features":len(probes),
            "collapsed_entrez_genes":len(values),"exact_wt_null_pairs":len(PAIRS),
            "biological_replicates_per_cell_line_status":1,
            "published_measurement":"normalized log2 irradiated/nonirradiated within each array"}
    (res/"summary.json").write_text(json.dumps(report,indent=2)+"\n")
    render(out,md,marker,delta)
    print(json.dumps(report,indent=2))

if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("--cache",type=Path,default=HERE/".cache")
    ap.add_argument("--output",type=Path,default=HERE);ap.add_argument("--offline",action="store_true")
    args=ap.parse_args();run(args.cache,args.output,args.offline)
