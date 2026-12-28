#!/usr/bin/env python3
"""Descriptive reanalysis of public processed RNA counts, not new experiments."""
from __future__ import annotations
import argparse
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
TIMES = {"0": 0, "10min": 10, "20min": 20, "45min": 45, "1h30min": 90,
         "3h": 180, "6h": 360, "12h": 720, "24h": 1440}
GROUPS = ("wt", "sog1-1")
MARKERS = {"AT5G20850": "RAD51", "AT4G21070": "BRCA1", "AT4G37490": "CYCB1;1", "AT1G07500": "SMR5"}

def digest(path: Path, algorithm: str = "sha256") -> str:
    h = hashlib.new(algorithm)
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()

def fetch(cache: Path, offline: bool) -> dict[str, Path]:
    manifest = json.loads((HERE / "inputs.json").read_text())
    cache.mkdir(parents=True, exist_ok=True)
    paths = {}
    for name, spec in manifest.items():
        path = cache / name
        if not path.exists():
            if offline:
                raise ValueError(f"Missing offline input: {name}")
            with tempfile.NamedTemporaryFile(dir=cache, delete=False) as tmp:
                temp_path = Path(tmp.name)
            try:
                subprocess.run(["curl", "--fail", "--silent", "--show-error",
                                "--location", "--retry", "2", "--max-time", "180",
                                "--output", str(temp_path), spec["url"]], check=True)
                if digest(temp_path) != spec["sha256"]:
                    raise ValueError(f"Unexpected SHA-256 for {name}; update requires review")
                temp_path.replace(path)
            finally:
                temp_path.unlink(missing_ok=True)
        if digest(path) != spec["sha256"]:
            raise ValueError(f"Unexpected SHA-256 for {name}")
        if "published_md5" in spec and digest(path, "md5") != spec["published_md5"]:
            raise ValueError(f"Unexpected published MD5 for {name}")
        paths[name] = path
    checksum = pd.read_csv(paths["nasa_checksums.tsv"], sep="\t", header=None, dtype=str)
    expected = manifest["counts.csv"]["published_md5"]
    matches = checksum.loc[checksum[0].eq("STAR_Unnormalized_Counts_GLbulkRNAseq.csv"), 1]
    if matches.tolist() != [expected]:
        raise ValueError("Published count-matrix checksum does not match pinned count matrix")
    return paths

def load_metadata(path: Path) -> pd.DataFrame:
    rows: dict[str, list[list[str]]] = {}
    with gzip.open(path, "rt") as stream:
        for line in stream:
            if line.startswith("!Sample_"):
                row = next(csv.reader([line], delimiter="\t"))
                rows.setdefault(row[0], []).append(row[1:])
    def single(name: str):
        [values] = rows[name]
        if len(values) != 36:
            raise ValueError(f"Unexpected number of samples in {name}")
        return values
    ids = single("!Sample_geo_accession")
    titles = single("!Sample_title")
    organisms = single("!Sample_organism_ch1")
    if set(organisms) != {"Arabidopsis thaliana"} or len(set(ids)) != 36:
        raise ValueError("Unexpected organism or duplicate accessions")
    fields = rows["!Sample_characteristics_ch1"]
    md = []
    for i, (sample, title) in enumerate(zip(ids, titles, strict=True)):
        match = re.fullmatch(r"t_vs_t0_(wt|sog1-1)_rep([12])_(.+)", title)
        if not match:
            raise ValueError(f"Unexpected sample title: {title}")
        group, replicate, time = match.groups()
        minute = TIMES[time]
        annotations = dict(term.split(": ", 1) for term in (row[i] for row in fields) if ": " in term)
        if annotations["genotype"] != ("wild-type" if group == "wt" else "sog1-1"):
            raise ValueError("Genotype metadata conflict")
        if annotations["time after ir"] != ("t0" if minute == 0 else time):
            raise ValueError("Time metadata conflict")
        if (minute == 0) != (annotations["treatment"] == "mock"):
            raise ValueError("Treatment metadata conflict")
        md.append((sample, group, int(replicate), minute))
    frame = pd.DataFrame(md, columns=["sample", "genotype", "replicate", "minute"])
    expected = {(g, r, t) for g in GROUPS for r in (1, 2) for t in TIMES.values()}
    if set(map(tuple, frame[["genotype","replicate","minute"]].to_numpy())) != expected:
        raise ValueError("Incomplete or duplicated design")
    return frame.set_index("sample")

def normalize(counts: pd.DataFrame):
    if counts.index.has_duplicates or not counts.columns.is_unique:
        raise ValueError("Duplicate genes or samples")
    arr = counts.to_numpy()
    if not np.isfinite(arr).all() or (arr < 0).any() or not np.equal(arr, np.floor(arr)).all():
        raise ValueError("Counts must be finite nonnegative integers")
    positive = counts.loc[(counts > 0).all(axis=1)]
    if positive.empty:
        raise ValueError("No genes positive across all samples")
    geometric = np.exp(np.log(positive).mean(axis=1))
    factors = positive.div(geometric, axis=0).median(axis=0)
    # Rescale factors to geometric mean 1 so the count pseudocount has a stable scale.
    # The common scale does not affect ratios before pseudocount addition.
    factors /= np.exp(np.log(factors).mean())
    return counts.div(factors, axis=1), factors, len(positive)

def effects(normalized, metadata, pseudocount=1.0):
    out = {}
    for group in GROUPS:
        baseline = normalized.loc[:, metadata.index[(metadata.genotype == group) & (metadata.minute == 0)]].mean(axis=1)
        for minute in TIMES.values():
            cols = metadata.index[(metadata.genotype == group) & (metadata.minute == minute)]
            mean = normalized.loc[:, cols].mean(axis=1)
            out[group, minute] = np.log2((mean + pseudocount)/(baseline + pseudocount))
    return pd.DataFrame(out)

def render(out, normalized, metadata, factors, retained, summaries, markers, effects_df):
    os.environ.setdefault("MPLCONFIGDIR", str(out / ".cache" / "mpl"))
    os.environ.setdefault("XDG_CACHE_HOME", str(out / ".cache"))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family":"DejaVu Sans", "font.size":10,
        "axes.spines.top":False,"axes.spines.right":False,
        "svg.hashsalt":"dnalab-study-001"})
    colors={"wt":"#127C7B","sog1-1":"#C45B32"}
    labels={"wt":"Wild type","sog1-1":"sog1-1"}
    xs=np.arange(len(TIMES))
    ticklabels=["0","10m","20m","45m","90m","3h","6h","12h","24h"]
    figs=out/"figures";figs.mkdir(exist_ok=True)
    def save(fig,name):
        fig.savefig(figs/(name+".svg"), bbox_inches="tight", metadata={"Date":None})
        fig.savefig(figs/(name+".png"), dpi=160,bbox_inches="tight", metadata={"Software":"DNALab"})
        plt.close(fig)
    fig,axes=plt.subplots(2,2,figsize=(10,6.4),sharex=True,layout="constrained")
    fig.suptitle("DNA damage response across a 24-hour time course",weight="bold",fontsize=15)
    for ax,(gene,name) in zip(axes.flat,MARKERS.items(),strict=True):
        if markers.loc[markers.gene_id==gene,"detected"].eq(False).all():
            ax.set_title(f"{name}  ·  {gene}",loc="left",weight="bold")
            ax.text(.5,.5,"No detected counts in all 36 samples\nEffect not estimable in this matrix",transform=ax.transAxes,
                    ha="center",va="center",color="#667085",fontsize=11)
            ax.set_yticks([]);ax.set_xticks(xs,ticklabels)
            continue
        for group in GROUPS:
            arr=markers[(markers.gene_id==gene)&(markers.genotype==group)]
            ax.plot(xs,arr.log2_effect,marker="o",ms=4,lw=2,color=colors[group],label=labels[group])
            ax.fill_between(xs,arr.minimum_rep_effect,arr.maximum_rep_effect,color=colors[group],alpha=.12)
        ax.axhline(0,color="#a3aab4",lw=.8)
        ax.set_title(f"{name}  ·  {gene}",loc="left",weight="bold")
        ax.set_ylabel("log₂ vs own t₀")
        ax.grid(axis="y",alpha=.2)
        ax.set_xticks(xs,ticklabels)
    axes[0,0].legend(frameon=False,loc="upper right")
    fig.supxlabel("Sampling time (categorical spacing); shaded range = two sample effects, not a confidence interval")
    save(fig,"marker-trajectories")
    fig,ax=plt.subplots(figsize=(10,4.5),layout="constrained")
    for g in GROUPS:
        a=summaries[(summaries.genotype==g)&(summaries.pseudocount==1.0)]
        ax.plot(xs,a.twofold_count,marker="o",lw=2,color=colors[g],label=labels[g])
    ax.set_title("Large expression shifts are not uniformly smaller in sog1-1",loc="left",weight="bold",fontsize=14)
    ax.set_ylabel("Genes with |log₂ effect| ≥ 1");ax.set_xticks(xs,ticklabels);ax.grid(axis="y",alpha=.2)
    ax.set_xlabel(f"{retained.sum():,} retained genes; descriptive threshold, not statistical significance")
    ax.legend(frameon=False);save(fig,"global-response")
    z=np.log2(normalized.loc[retained].to_numpy()+1).T
    z-=z.mean(axis=0)
    u,s,_=np.linalg.svd(z,full_matrices=False)
    xy=u[:,:2]*s[:2]
    v=100*s**2/(s**2).sum()
    fig,ax=plt.subplots(figsize=(7,5),layout="constrained")
    for g in GROUPS:
        idx=np.where(metadata.genotype.to_numpy()==g)[0]
        ax.scatter(xy[idx,0],xy[idx,1],label=labels[g],color=colors[g],s=35,alpha=.85)
        for i in idx:
            ax.annotate(str(metadata.minute.iloc[i]),xy[i],fontsize=7,xytext=(3,2),textcoords="offset points")
    ax.set_title("Sample structure · exploratory PCA",loc="left",weight="bold")
    ax.set_xlabel(f"PC1 ({v[0]:.1f}% variance)");ax.set_ylabel(f"PC2 ({v[1]:.1f}% variance)")
    ax.legend(frameon=False);ax.grid(alpha=.15);save(fig,"sample-pca")
    return [float(x) for x in v[:2]]

def run(cache:Path,out:Path,offline=False):
    paths=fetch(cache,offline)
    md=load_metadata(paths["metadata.txt.gz"])
    counts=pd.read_csv(paths["counts.csv"],index_col=0)
    if set(counts.columns)!=set(md.index) or counts.shape!=(32833,36):
        raise ValueError("Count matrix and metadata do not match pinned dataset")
    counts=counts.loc[:,md.index]
    normalized,factors,npositive=normalize(counts)
    retained=(counts>=10).sum(axis=1)>=2
    out.mkdir(parents=True,exist_ok=True)
    res=out/"results";res.mkdir(exist_ok=True)
    summary=[]; marker_rows=[]
    for pseudo in (0.5,1.0,2.0):
        ef=effects(normalized,md,pseudo)
        for (g,t),col in ef.items():
            v=col[retained]
            summary.append((g,t,pseudo,int((abs(v)>=1).sum()),float(abs(v).mean())))
    effects_df=effects(normalized,md)
    for gene,label in MARKERS.items():
        for g in GROUPS:
            baseline=normalized.loc[gene,md.index[(md.genotype==g)&(md.minute==0)]].mean()
            for t in TIMES.values():
                samples=normalized.loc[gene,md.index[(md.genotype==g)&(md.minute==t)]]
                # Each replicate relative to the same two-sample baseline mean.
                v=np.log2((samples+1)/(baseline+1))
                detected = bool(counts.loc[gene].sum()>0)
                marker_rows.append((gene,label,g,t,detected,float(effects_df[g,t][gene]) if detected else np.nan,
                                    float(v.min()) if detected else np.nan,float(v.max()) if detected else np.nan))
    summary=pd.DataFrame(summary,columns=["genotype","minute","pseudocount","twofold_count","mean_absolute_log2_effect"])
    markers=pd.DataFrame(marker_rows,columns=["gene_id","marker","genotype","minute","detected","log2_effect","minimum_rep_effect","maximum_rep_effect"])
    qc=md.assign(library_count=counts.sum(),size_factor=factors)
    qc.to_csv(res/"sample-qc.csv",float_format="%.8g")
    summary.to_csv(res/"global-response.csv",index=False,float_format="%.8g")
    markers.to_csv(res/"marker-effects.csv",index=False,float_format="%.8g")
    # Descriptive genotype-by-time contrast table, for each gene with adequate counts.
    contrast=effects_df["wt"]-effects_df["sog1-1"]
    contrast.loc[retained].to_csv(res/"contrast-log2.tsv",sep="\t",float_format="%.6g")
    variance=render(out,normalized,md,factors,retained,summary,markers,effects_df)
    report={"samples":len(md),"genes":len(counts),"retained_genes":int(retained.sum()),
            "positive_all_samples":npositive,"size_factor_range":[float(factors.min()),float(factors.max())],
            "library_range":[int(counts.sum().min()),int(counts.sum().max())],
            "pca_variance_percent":variance,
            "threshold":"abs(log2 effect) >= 1; not significance",
            "versions":{"numpy":np.__version__,"pandas":pd.__version__}}
    (res/"summary.json").write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps(report,indent=2))
    # A complete contrast table is generated locally, not committed.
if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--cache",type=Path,default=HERE/".cache")
    p.add_argument("--output",type=Path,default=HERE)
    p.add_argument("--offline",action="store_true")
    a=p.parse_args()
    run(a.cache,a.output,a.offline)
