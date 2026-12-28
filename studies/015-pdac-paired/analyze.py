#!/usr/bin/env python3
"""Matched tissue expression comparison; no individual measurements exported."""
from pathlib import Path
import argparse,importlib.util,json,os,re
import numpy as np,pandas as pd
from scipy import stats
HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location("host",HERE.parent/"014-hcv-host-fibrosis"/"analyze.py")
host=importlib.util.module_from_spec(spec);spec.loader.exec_module(host)
def load(cache,series,panels,method="median",repeat=True):
    x,h,ch=host.read_matrix(cache/(series+".gz"),{"!Sample_geo_accession","!Sample_title","!Sample_source_name_ch1","tissue","patient","sample"})
    x.index=x.index.astype(str)
    labels={}
    for i,(c,t,s) in enumerate(zip(x.columns,h["!Sample_title"],h["!Sample_source_name_ch1"])):
        if series=="gse28735":
            m=re.fullmatch(r"human pancreatic (tumor|nontumor) tissue, patient sample (\d+)",t);typ,person=m.groups()
            group={"tumor":"T","nontumor":"N"}[typ]
            assert s==("tumor tissue" if group=="T" else "non-tumor tissue")+", patient "+person
            assert ch["tissue"][i]==group
        else:
            m=re.fullmatch(r"([NT])(\d+)(_rep)?",t);group,person,r=m.groups()
            assert int(person)==int(ch["patient"][i]) and ch["sample"][i]=={"N":"normal","T":"tumor"}[group] and s=="pancreas"
            if r and not repeat:continue
        labels.setdefault((person,group),[]).append(c)
    subjects=sorted({k[0] for k in labels},key=int)
    assert len(subjects)==(45 if series=="gse28735" else 36)
    assert set(labels)=={(i,g) for i in subjects for g in ["N","T"]}
    assert sum(len(v) for v in labels.values())==(90 if series=="gse28735" else 78 if repeat else 72)
    assert all(1<=len(v)<=2 for v in labels.values())
    v=pd.DataFrame({k:x[cols].mean(axis=1) for k,cols in labels.items()})
    v.columns=pd.MultiIndex.from_tuples(v.columns)
    g,ids,nprobes=host.collapse(v,host.anno(cache/("gpl6244.gz" if series=="gse28735" else "gpl570.gz")),[g for v in panels.values() for g in v],method)
    return g,ids,nprobes,subjects
def paired(d):
    d=np.asarray(d,float);n=len(d);m=d.mean();se=d.std(ddof=1)/np.sqrt(n);c=stats.t.ppf(.975,n-1)*se
    p=2*stats.t.sf(abs(m/se),n-1) if se>0 else (1. if m==0 else 0.)
    return float(m),float(m-c),float(m+c),float(p)
def differences(s,subjects):
    return np.column_stack([s[(i,"T")].to_numpy()-s[(i,"N")].to_numpy() for i in subjects])
def summarize(g,subjects,panels,inference):
    s=host.panelscores(g,panels);d=differences(s,subjects)
    rows=[]
    for k,x in zip(s.index,d):
        n=len(x);m=x.mean();loo=(x.sum()-x)/(n-1)
        rows.append((k,n,len(panels[k]),m,float(loo.min()),float(loo.max()),sum(x>0)/n,*(paired(x)[1:] if inference else [np.nan]*3)))
    r=pd.DataFrame(rows,columns=["panel","pairs","genes","delta_z","leave_one_out_min","leave_one_out_max","fraction_positive","ci_low","ci_high","p"])
    if inference:r["q"]=host.bh(r.p)
    gd=differences(g,subjects)
    rows=[]
    for k,x in zip(g.index,gd):
        rows.append((k,next(p for p,v in panels.items() if k in v),len(x),x.mean(),*(paired(x)[1:] if inference else [np.nan]*3)))
    q=pd.DataFrame(rows,columns=["gene","panel","pairs","delta_log2","ci_low","ci_high","p"])
    if inference:q["q"]=host.bh(q.p)
    return r,q
def run(out,offline):
    cache=host.fetch(HERE,offline);panels=json.loads((HERE/"panels.json").read_text())
    a,ai,_,an=load(cache,"gse28735",panels);b,bi,_,bn=load(cache,"gse15471",panels)
    common={k:[g for g in gs if g in ai and g in bi and ai[g]==bi[g]] for k,gs in panels.items()}
    assert all(len(v)>=3 for v in common.values())
    genes=[g for gs in common.values() for g in gs]
    p,q=summarize(a.loc[genes],an,common,True)
    s,t=summarize(b.loc[genes],bn,common,False)
    a2,_,_,an2=load(cache,"gse28735",panels,"mean");p2,q2=summarize(a2.loc[genes],an2,common,True)
    b2,_,_,bn2=load(cache,"gse15471",panels,"median",False);s2,t2=summarize(b2.loc[genes],bn2,common,False)
    dest=out/"results";dest.mkdir(parents=True,exist_ok=True)
    for name,df in [("primary-panels",p),("primary-genes",q),("external-panels",s),("external-genes",t),("primary-mean-probes",p2),("external-no-repeat",s2)]:
        # secondary cohort has a documented QC exclusion not identifiable from matrix;
        # report descriptive summaries only and do not output blank significance fields.
        if name.startswith("external"):df=df.drop(columns=["ci_low","ci_high","p"],errors="ignore")
        df.to_csv(dest/(name+".csv"),index=False,float_format="%.10g")
    (dest/"panel-overlap.json").write_text(json.dumps(common,indent=2)+"\n")
    render(out,p,s);print(common);print(p.to_string(index=False));print(s.to_string(index=False));print(s2.to_string(index=False))
def render(out,p,s):
    os.environ.setdefault("MPLCONFIGDIR",str(out/".cache"/"mpl"));os.environ.setdefault("XDG_CACHE_HOME",str(out/".cache"))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family":"DejaVu Sans","svg.hashsalt":"dnalab-study-015","axes.spines.top":False,"axes.spines.right":False})
    d=out/"figures";d.mkdir(exist_ok=True)
    fig,axs=plt.subplots(1,2,figsize=(12,4.7),layout="constrained")
    y=np.arange(len(p))
    axs[0].errorbar(p.delta_z,y,xerr=[p.delta_z-p.ci_low,p.ci_high-p.delta_z],fmt="o",color="#127C7B",capsize=3)
    axs[1].errorbar(s.delta_z,y,xerr=[s.delta_z-s.leave_one_out_min,s.leave_one_out_max-s.delta_z],fmt="o",color="#C45B32",capsize=3)
    axs[0].set_title("GSE28735 · 45 matched pairs",loc="left",weight="bold");axs[1].set_title("GSE15471 · 36 archived pairs",loc="left",weight="bold")
    axs[0].set_xlabel("Mean paired score difference; pointwise 95% CI");axs[1].set_xlabel("Mean paired score difference; leave-one-pair-out range")
    for ax in axs:
        ax.set_yticks(y,p.panel);ax.invert_yaxis();ax.axvline(0,color="#667085",lw=.8);ax.grid(axis="x",alpha=.2);ax.set_xlim(-2.2,2.2)
    fig.suptitle("Pancreatic tissue expression · tumor minus same-person non-tumor\nExternal cohort is descriptive (documented QC exclusion unresolved)",fontsize=13,weight="bold")
    fig.savefig(d/"paired-panel-summary.svg",metadata={"Date":None},bbox_inches="tight");plt.close(fig)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--offline",action="store_true");p.add_argument("--output",type=Path,default=HERE);a=p.parse_args();run(a.output,a.offline)
