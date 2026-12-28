#!/usr/bin/env python3
"""Public host-expression reanalysis. Export group aggregates, never individual records."""
from pathlib import Path
import argparse,csv,gzip,hashlib,json,os,re,subprocess,tempfile
import numpy as np,pandas as pd
from scipy import stats
HERE=Path(__file__).resolve().parent
def fetch(here,offline):
    cache=here/".cache";cache.mkdir(exist_ok=True)
    for name,s in json.loads((here/"inputs.json").read_text()).items():
        p=cache/name
        if not p.exists():
            if offline:raise ValueError("missing input")
            with tempfile.NamedTemporaryFile(dir=cache,delete=False) as f:tmp=Path(f.name)
            try:
                subprocess.run(["curl","-fsSL","--max-time","180","-o",str(tmp),s["url"]],check=True)
                if hashlib.sha256(tmp.read_bytes()).hexdigest()!=s["sha256"]:raise ValueError("checksum")
                tmp.replace(p)
            finally:tmp.unlink(missing_ok=True)
        if hashlib.sha256(p.read_bytes()).hexdigest()!=s["sha256"]:raise ValueError("checksum")
    return cache
def read_matrix(path,metadata):
    h={};ch={}
    with gzip.open(path,"rt") as f:
        for l in f:
            if l.startswith("!series_matrix_table_begin"):break
            p=next(csv.reader([l],delimiter="\t"));k=p[0] if p else ""
            if k in metadata:h[k]=p[1:]
            if k=="!Sample_characteristics_ch1":
                key=p[1].split(":")[0]
                if key in metadata:ch[key]=[x.split(": ",1)[-1] for x in p[1:]]
        x=pd.read_csv(f,sep="\t",index_col=0,comment="!")
    if x.index.has_duplicates or not np.isfinite(x.to_numpy()).all():raise ValueError("unexpected matrix")
    if x.columns.tolist()!=h["!Sample_geo_accession"]:raise ValueError("sample order")
    return x,h,ch
def anno(path):
    with gzip.open(path,"rt") as f:
        for l in f:
            if l.startswith("ID\t"):
                fields=l.rstrip().split("\t");break
        a=pd.read_csv(f,sep="\t",names=fields,usecols=["ID","Gene symbol","Gene ID"],dtype=str,keep_default_na=False)
    return a
def collapse(x,a,genes,method="median"):
    a=a[a["Gene symbol"].isin(genes)&a["Gene ID"].str.fullmatch(r"\d+")].copy()
    if a.ID.duplicated().any():raise ValueError("duplicate annotation")
    p={};m={};counts={}
    for g in genes:
        z=a[a["Gene symbol"]==g]
        ids=set(z["Gene ID"])
        if len(ids)!=1:continue
        selected=[i for i in z.ID if i in x.index]
        if not selected:continue
        v=x.loc[selected]
        p[g]=v.median(axis=0) if method=="median" else v.mean(axis=0)
        m[g]=next(iter(ids));counts[g]=len(selected)
    return pd.DataFrame(p).T,m,counts
def bh(p):
    a=np.asarray(p,float);order=np.argsort(a);q=np.empty_like(a)
    q[order]=np.minimum.accumulate((a[order]*len(a)/np.arange(1,len(a)+1))[::-1])[::-1]
    return np.minimum(1,q)
def welch(a,b):
    """Group b minus a, unequal variance CI and two-sided test."""
    a,b=np.asarray(a),np.asarray(b);d=b.mean()-a.mean()
    va=a.var(ddof=1)/len(a);vb=b.var(ddof=1)/len(b)
    se=np.sqrt(va+vb);df=(va+vb)**2/(va**2/(len(a)-1)+vb**2/(len(b)-1))
    c=stats.t.ppf(.975,df)*se;p=2*stats.t.sf(abs(d/se),df)
    return float(d),float(d-c),float(d+c),float(p)
def panelscores(x,panels):
    mean=x.mean(axis=1);sd=x.std(axis=1,ddof=1);active=x.loc[sd>0]
    z=active.sub(mean.loc[active.index],axis=0).div(sd.loc[active.index],axis=0)
    return pd.DataFrame({k:z.loc[[g for g in v if g in z.index]].mean() for k,v in panels.items()}).T
def primary(cache,panels,method="median"):
    x,h,_=read_matrix(cache/"gse14323-GPL571.gz",{"!Sample_geo_accession","!Sample_title","!Sample_source_name_ch1"})
    titles=h["!Sample_title"];source=h["!Sample_source_name_ch1"]
    n=[c for c,t,s in zip(x.columns,titles,source) if re.fullmatch(r"Normal, biological rep \d+",t) and s=="Normal liver tissue"]
    f=[c for c,t,s in zip(x.columns,titles,source) if re.fullmatch(r"cirrhosis, biological rep \d+",t) and s=="liver tissue with cirrhosis"]
    assert len(n)==19 and len(f)==41 and not set(n)&set(f)
    x=x[n+f]
    z,ids,counts=collapse(x,anno(cache/"gpl571.gz"),[g for v in panels.values() for g in v],method)
    s=panelscores(z,panels)
    rows=[(k,len([g for g in v if g in z.index]),*welch(s.loc[k,n],s.loc[k,f])) for k,v in panels.items()]
    p=pd.DataFrame(rows,columns=["panel","genes","delta_z","ci_low","ci_high","p"]);p["q"]=bh(p.p)
    rows=[(k,g,counts[g],*welch(z.loc[g,n],z.loc[g,f])) for k,v in panels.items() for g in v if g in z.index]
    r=pd.DataFrame(rows,columns=["panel","gene","probes","delta_log2","ci_low","ci_high","p"]);r["q"]=bh(r.p)
    return p,r,ids
def compartment(cache,panels,ids):
    x,h,ch=read_matrix(cache/"gse33650.gz",{"!Sample_geo_accession","!Sample_title","!Sample_source_name_ch1","ishak fibrosis","gender","race","age"})
    labels={};checks={};groups={};source=h["!Sample_source_name_ch1"]
    for i,(c,t,s) in enumerate(zip(x.columns,h["!Sample_title"],source)):
        m=re.fullmatch(r"(Low|High)(\d+), (HP|PT)(\d+)",t);g,n,tis,rep=m.groups();key=(g+n,tis)
        assert s=={"HP":"Liver Hepatic Parenchyma","PT":"Liver Portal Tract"}[tis]
        labels.setdefault(key,[]).append(c);groups[g+n]=g
        for k,v in ch.items():checks.setdefault((g+n,k),set()).add(v[i])
    assert len(groups)==9 and len(labels)==18 and len(x.columns)==72
    assert all(len(v)==(6 if k[1]=="HP" else 2) for k,v in labels.items())
    assert all(len(v)==1 for (sub,k),v in checks.items() if k=="ishak fibrosis")
    v={g:ids[g]+"_at" for g in ids if ids[g]+"_at" in x.index}
    x=x.loc[list(v.values())];x.index=list(v)
    z=pd.DataFrame({key:x[cols].mean(axis=1) for key,cols in labels.items()});s=panelscores(z,panels)
    rows=[]
    for k,gs in panels.items():
        for t in ("HP","PT","PT_minus_HP"):
            a=[];b=[]
            for person,g in groups.items():
                val=s.loc[k,(person,t)] if t!="PT_minus_HP" else s.loc[k,(person,"PT")]-s.loc[k,(person,"HP")]
                (a if g=="Low" else b).append(val)
            rows.append((k,t,len([g for g in gs if g in z.index]),len(a),len(b),np.mean(a),np.mean(b),np.mean(b)-np.mean(a)))
    # Report only variable-name inconsistency counts, never demographics or person labels.
    qc={k:sum(len(v)>1 for (sub,k2),v in checks.items() if k==k2) for k in ch}
    return pd.DataFrame(rows,columns=["panel","contrast_context","genes","low_subjects","high_subjects","low_mean_z","high_mean_z","difference"]),qc
def run(out,offline):
    cache=fetch(HERE,offline);panels=json.loads((HERE/"panels.json").read_text())
    p,g,ids=primary(cache,panels);p2,g2,_=primary(cache,panels,"mean");c,qc=compartment(cache,panels,ids)
    out.mkdir(exist_ok=True);dest=out/"results";dest.mkdir(exist_ok=True)
    for name,df in [("bulk-panels",p),("bulk-genes",g),("bulk-panels-mean-probes",p2),("bulk-genes-mean-probes",g2),("compartment-panels",c)]:
        df.to_csv(dest/(name+".csv"),index=False,float_format="%.10g")
    (dest/"metadata-qc.json").write_text(json.dumps(qc,indent=2)+"\n")
    render(out,p,c);print(p.to_string(index=False));print(c.to_string(index=False));print(qc)
def render(out,p,c):
    os.environ.setdefault("MPLCONFIGDIR",str(out/".cache"/"mpl"))
    os.environ.setdefault("XDG_CACHE_HOME",str(out/".cache"))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family":"DejaVu Sans","svg.hashsalt":"dnalab-study-014","axes.spines.top":False,"axes.spines.right":False})
    d=out/"figures";d.mkdir(exist_ok=True)
    fig,axs=plt.subplots(1,2,figsize=(12,4.8),layout="constrained")
    y=np.arange(len(p))
    axs[0].errorbar(p.delta_z,y,xerr=[p.delta_z-p.ci_low,p.ci_high-p.delta_z],fmt="o",color="#127C7B",capsize=3)
    axs[0].set_yticks(y,p.panel);axs[0].invert_yaxis();axs[0].set_xlabel("Mean standardized panel difference (95% CI)")
    axs[0].set_title("Bulk liver · 41 cirrhosis vs 19 normal",loc="left",weight="bold")
    for t,off,color,label in [("HP",-.22,"#127C7B","Hepatic parenchyma"),("PT",0,"#D58C32","Portal tract"),("PT_minus_HP",.22,"#5872B0","PT–HP contrast")]:
        x=c[c.contrast_context==t];axs[1].barh(y+off,x.difference,height=.19,color=color,label=label)
    axs[1].set_yticks(y,p.panel);axs[1].invert_yaxis();axs[1].set_xlabel("Difference in mean standardized panel score");axs[1].set_title("Independent compartment data · 4 high vs 5 low",loc="left",weight="bold")
    axs[1].legend(frameon=False,fontsize=8)
    for ax in axs:ax.axvline(0,lw=.8,color="#6B7380");ax.grid(axis="x",alpha=.2)
    fig.suptitle("Host liver expression and fibrosis · observational tissue contrasts\nDifferent sources and contrasts; magnitudes not directly comparable",fontsize=14,weight="bold")
    fig.savefig(d/"host-panel-summary.svg",metadata={"Date":None},bbox_inches="tight");plt.close(fig)
if __name__=="__main__":
    a=argparse.ArgumentParser();a.add_argument("--offline",action="store_true");a.add_argument("--output",type=Path,default=HERE);q=a.parse_args();run(q.output,q.offline)
