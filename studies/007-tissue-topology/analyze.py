#!/usr/bin/env python3
"""Descriptive topology analysis of five published aggregate tissue samples."""
from pathlib import Path
import argparse,hashlib,json,re,subprocess,tempfile,os
import numpy as np,pandas as pd
HERE=Path(__file__).resolve().parent
URL="https://journals.plos.org/ploscompbiol/article/file?type=supplementary&id=10.1371/journal.pcbi.1000412.s003"
SHA256="590a72134eb75b61100063c78e376d0da46350e33d347e0db3381b3d010ef01e"
SAMPLES={"Drosophila":("animal","larval wing disc",2172),"Xenopus":("animal","tadpole tail epidermis",1051),"Hydra":("animal","outer epidermis",602),"Anagallis":("plant","shoot meristem",392),"Cucumber":("plant","epidermis",1000)}
# Independently checked against the primary report, Gibson et al. 2006 Methods.
ANIMAL_COUNTS={"Drosophila":[0,64,606,993,437,69,3,0],"Xenopus":[2,40,305,451,191,52,8,2],"Hydra":[0,16,159,278,125,23,1,0]}
def source(cache,offline):
    cache.mkdir(parents=True,exist_ok=True);p=cache/"empirical.doc"
    if not p.exists():
        if offline:raise ValueError("source cache missing")
        with tempfile.NamedTemporaryFile(dir=cache,delete=False) as f:tmp=Path(f.name)
        try:
            subprocess.run(["curl","--fail","--silent","--show-error","--location","--max-time","60","--output",str(tmp),URL],check=True)
            if hashlib.sha256(tmp.read_bytes()).hexdigest()!=SHA256:raise ValueError("source checksum")
            tmp.replace(p)
        finally:tmp.unlink(missing_ok=True)
    data=p.read_bytes()
    if hashlib.sha256(data).hexdigest()!=SHA256:raise ValueError("source checksum")
    return data
def parse(data):
    # The checksum-pinned legacy DOC stores this table as single-byte text with
    # 0x07 cell separators. Parse only this expected table; do not execute macros.
    header=b"Organism\x073\x074\x075\x076\x077\x078\x079\x07\x07"
    if data.count(header)!=1:raise ValueError("unexpected degree header")
    rows=data.split(header,1)[1].split(b"\rShape distribution data",1)[0].split(b"\x07\x07")
    values={}
    for row in rows:
        parts=row.split(b"\x07")
        if len(parts)!=8:continue
        m=re.fullmatch(rb"([A-Za-z ]+) \(([0-9,]+) cells\)",parts[0])
        if not m:continue
        name=m[1].decode("ascii")
        if name not in SAMPLES:continue # mitotic sample is biologically distinct
        n=int(m[2].replace(b",",b""))
        if n!=SAMPLES[name][2] or name in values:raise ValueError("metadata mismatch")
        p=[]
        for raw in parts[1:]:
            if raw==b"\xa0":p.append(0.0) # blank degree-3 entry, verified below
            elif re.fullmatch(rb"[0-9]+\.[0-9]{2}%",raw):p.append(float(raw[:-1]))
            else:raise ValueError("unexpected percentage")
        # At n<=2172, rounding to 0.01 percentage point permits at most one integer.
        c=np.rint(np.array(p)*n/100).astype(int)
        if np.max(np.abs(c/n*100-p))>.00500001:raise ValueError("counts incompatible with reported rounding")
        if name=="Xenopus":
            if n-c.sum()!=2:raise ValueError("unexpected omitted class")
            c=np.append(c,2) # confirmed degree 10 in Gibson et al. Methods, not guessed
        else:
            if c.sum()!=n:raise ValueError("unaccounted cells")
            c=np.append(c,0)
        if name in ANIMAL_COUNTS and c.tolist()!=ANIMAL_COUNTS[name]:raise ValueError("mismatch with independent primary count transcription")
        values[name]=c
    if set(values)!=set(SAMPLES):raise ValueError("incomplete table")
    return pd.DataFrame(values,index=range(3,11)).T
def summarize(counts):
    p=counts.div(counts.sum(axis=1),axis=0)
    degrees=np.array(p.columns);mean=p.to_numpy()@degrees
    stdev=np.sqrt(((degrees[None,:]-mean[:,None])**2*p.to_numpy()).sum(axis=1))
    meta=pd.DataFrame([{"name":k,"kingdom":v[0],"tissue":v[1],"n_cells":v[2]} for k,v in SAMPLES.items()]).set_index("name")
    meta=meta.loc[p.index];meta["mean_degree"]=mean;meta["degree_sd"]=stdev;meta["degree_6_pct"]=100*p[6]
    tv=np.abs(p.to_numpy()[:,None,:]-p.to_numpy()[None,:,:]).sum(axis=2)/2
    return meta,p,pd.DataFrame(tv,index=p.index,columns=p.index)
def render(out,summary,p,tv):
    os.environ.setdefault("MPLCONFIGDIR",str(out/".cache"/"mpl"))
    os.environ.setdefault("XDG_CACHE_HOME",str(out/".cache"))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family":"DejaVu Sans","svg.hashsalt":"dnalab-study-007","axes.spines.top":False,"axes.spines.right":False})
    fig,axs=plt.subplots(1,2,figsize=(11.8,4.7),layout="constrained")
    for i,name in enumerate(p.index):
        ax=axs[0];animal=summary.loc[name,"kingdom"]=="animal"
        ax.plot(p.columns,100*p.loc[name],marker="o",ls="-" if animal else "--",label=f"{name} (n={summary.loc[name,'n_cells']:,})",color=["#127C7B","#3179AF","#5A6CA8","#C45B32","#E19A35"][i],lw=2)
    axs[0].set_xticks(p.columns);axs[0].set_xlabel("Observed polygon sides");axs[0].set_ylabel("Cells (%)");axs[0].set_title("Empirical local topology",loc="left",weight="bold");axs[0].legend(frameon=False,fontsize=8);axs[0].grid(alpha=.2)
    m=axs[1].imshow(100*tv,cmap="YlGnBu",vmin=0)
    for i in range(len(tv)):
        for j in range(len(tv)):
            axs[1].text(j,i,f"{100*tv.iloc[i,j]:.1f}",ha="center",va="center",color="white" if tv.iloc[i,j]>.043 else "#172B38",fontsize=9)
    axs[1].set_xticks(range(len(tv)),tv.columns,rotation=38,ha="right");axs[1].set_yticks(range(len(tv)),tv.index);axs[1].set_title("Distribution difference · total variation (%)",loc="left",weight="bold");fig.colorbar(m,ax=axs[1],shrink=.8)
    fig.suptitle("Five tissues, similar local polygon histograms\nPublished cell counts; solid animal / dashed plant",weight="bold",fontsize=14)
    figdir=out/"figures";figdir.mkdir(exist_ok=True,parents=True)
    fig.savefig(figdir/"empirical-topology.svg",bbox_inches="tight",metadata={"Date":None});fig.savefig(figdir/"empirical-topology.png",dpi=160,bbox_inches="tight");plt.close(fig)
def run(out,cache,offline):
    counts=parse(source(cache,offline));summary,p,tv=summarize(counts)
    res=out/"results";res.mkdir(parents=True,exist_ok=True)
    counts.to_csv(res/"polygon-counts.csv",index_label="sample")
    summary.to_csv(res/"sample-summary.csv",index_label="sample",float_format="%.8g")
    tv.to_csv(res/"distance-matrix.csv",index_label="sample",float_format="%.8g")
    render(out,summary,p,tv);print(summary.to_string(),tv.to_string())
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--output",type=Path,default=HERE);p.add_argument("--cache",type=Path,default=HERE/".cache");p.add_argument("--offline",action="store_true");a=p.parse_args();run(a.output,a.cache,a.offline)
