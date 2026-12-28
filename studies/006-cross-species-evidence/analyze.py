#!/usr/bin/env python3
"""Marker-level synthesis of previously generated tables; signs only, no pooling."""
from pathlib import Path
import argparse,json,os
import numpy as np
import pandas as pd
HERE=Path(__file__).resolve().parent
os.environ.setdefault("MPLCONFIGDIR",str(HERE/".cache"/"mpl"))
os.environ.setdefault("XDG_CACHE_HOME",str(HERE/".cache"))
ROWS=["CDKN1A","MDM2","PLK1","AURKB","RAD51","BRCA1"]
def sign(x):
    if pd.isna(x):return "not available"
    return "positive" if x>0 else "negative" if x<0 else "zero"
def summarize(root):
    human=pd.read_csv(root/"002-human-tp53/results/within-line-contrasts.csv").set_index("marker")
    model=pd.read_csv(root/"005-replicated-count-model/results/marker-model.csv")
    model=model.query("filter == 'primary'")
    mouse=model.query("dataset == 'mouse'").set_index("marker")
    plant=model.query("dataset == 'plant'").set_index("marker")
    snapshot=json.loads((HERE/"orthology-snapshot.json").read_text())
    mapping={}
    for source in snapshot.values():
        rows={m["tax_id"]:m for m in source["mapping"]}
        mapping[rows["9606"]["symbol"]]=rows["10090"]["symbol"]
    if set(mapping)!=set(ROWS):raise ValueError("orthology snapshot does not match marker panel")
    records=[]
    for marker in ROWS:
        # Human table is null minus WT; invert to align qualitative direction.
        for line in ("HCT116","RKO","SW48"):
            records.append((marker,"human "+line,sign(-human.loc[marker,line]),"descriptive only"))
        for kind,data,m in (("mouse",mouse,mapping[marker]),("plant 90m",plant,marker)):
            if (kind=="plant 90m" and marker not in {"RAD51","BRCA1"}) or m not in data.index or pd.isna(data.loc[m,"log2FoldChange"]):
                records.append((marker,kind,"not available","not analyzed for this correspondence"))
            else:
                row=data.loc[m]
                records.append((marker,kind,sign(row.log2FoldChange),"BH q<0.05" if row.padj<.05 else "not significant or not tested"))
    return pd.DataFrame(records,columns=["marker","dataset","direction_WT_minus_mutant","evidence"])
def render(df,out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family":"DejaVu Sans","svg.hashsalt":"dnalab-study-006"})
    cols=list(df.dataset.unique()); colors={"positive":"#127C7B","negative":"#C45B32","zero":"#8793A5","not available":"#E5E7EB"}
    fig,ax=plt.subplots(figsize=(10,4.8),layout="constrained")
    for y,marker in enumerate(ROWS):
        for x,c in enumerate(cols):
            row=df[(df.marker==marker)&(df.dataset==c)].iloc[0]
            d=row.direction_WT_minus_mutant
            ax.add_patch(plt.Rectangle((x-.44,y-.40),.88,.80,facecolor=colors[d],edgecolor="white"))
            ax.text(x,y,{"positive":"+","negative":"−","zero":"0","not available":"—"}[d]+("*" if row.evidence=="BH q<0.05" else ""),ha="center",va="center",fontsize=18,weight="bold",color="white" if d!="not available" else "#667085")
    ax.set_xticks(range(len(cols)),[i.replace("human ","Human\n") for i in cols]);ax.set_yticks(range(len(ROWS)),ROWS)
    ax.set_xlim(-.5,len(cols)-.5);ax.set_ylim(len(ROWS)-.5,-.5);ax.tick_params(length=0)
    for spine in ax.spines.values():spine.set_visible(False)
    ax.set_title("Same question, distinct evidence · signs, not comparable magnitudes",loc="left",fontsize=14,weight="bold")
    ax.set_xlabel("+ / − = WT response larger / smaller than mutant response\n* = within-dataset BH q<0.05; human columns descriptive only; — = not analyzed",labelpad=12)
    figdir=out/"figures";figdir.mkdir(parents=True,exist_ok=True)
    fig.savefig(figdir/"evidence-matrix.svg",bbox_inches="tight",metadata={"Date":None});fig.savefig(figdir/"evidence-matrix.png",dpi=160,bbox_inches="tight")
    plt.close(fig)
def run(out):
    df=summarize(HERE.parent);res=out/"results";res.mkdir(parents=True,exist_ok=True)
    df.to_csv(res/"evidence.csv",index=False);render(df,out)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--output",type=Path,default=HERE);a=p.parse_args();run(a.output)
