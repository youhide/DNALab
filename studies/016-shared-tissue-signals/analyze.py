#!/usr/bin/env python3
"""Prespecified human pathway scores across observational tissue cohorts."""
from pathlib import Path
import argparse,csv,gzip,importlib.util,json,os
import numpy as np,pandas as pd
from scipy import stats
HERE=Path(__file__).resolve().parent
def module(name,folder):
    s=importlib.util.spec_from_file_location(name,HERE.parent/folder/"analyze.py");m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
host=module("host","014-hcv-host-fibrosis");pdac=module("pdac","015-pdac-paired")
PATHWAYS={"ECM organization":"R-HSA-1474244","Innate immune system":"R-HSA-168249"}
DUCT=["KRT7","KRT19","EPCAM","SOX9"]
def curated(path):
    r={k:set() for k in PATHWAYS}
    inv={v:k for k,v in PATHWAYS.items()}
    with path.open() as f:
        for l in f:
            p=l.rstrip("\n").split("\t")
            if len(p)==6 and p[5]=="Homo sapiens" and p[1] in inv and p[0].isdigit():r[inv[p[1]]].add(p[0])
    return r
def platform(a):
    z=a[a["Gene ID"].str.fullmatch(r"\d+") & a["Gene symbol"].str.fullmatch(r"[A-Za-z0-9_.-]+")].copy()
    g=z.groupby("Gene ID")["Gene symbol"].nunique();s=z.groupby("Gene symbol")["Gene ID"].nunique()
    z=z[z["Gene ID"].map(g)==1];z=z[z["Gene symbol"].map(s)==1]
    return dict(z[["Gene ID","Gene symbol"]].drop_duplicates().itertuples(index=False,name=None)),z
def array_group(cache,series):
    x,h,_=host.read_matrix(cache/(series+".gz"),{"!Sample_geo_accession","!Sample_title","!Sample_source_name_ch1"})
    if series=="gse14323-GPL571":
        n=[c for c,s in zip(x.columns,h["!Sample_source_name_ch1"]) if s=="Normal liver tissue"]
        f=[c for c,s in zip(x.columns,h["!Sample_source_name_ch1"]) if s=="liver tissue with cirrhosis"]
        assert len(n)==19 and len(f)==41
        return x[n+f],n,f,None
    n=[c for c,s in zip(x.columns,h["!Sample_source_name_ch1"]) if s=="human liver; normal liver tissue"]
    f=[c for c,s in zip(x.columns,h["!Sample_source_name_ch1"]) if s in ["human liver; cirrhotic liver tissue","human liver; cirrhotic liver tissue from patients without HCC"]]
    hccfree=[c for c,s in zip(x.columns,h["!Sample_source_name_ch1"]) if s=="human liver; cirrhotic liver tissue from patients without HCC"]
    assert len(n)==10 and len(f)==13 and len(hccfree)==3
    return x[n+f],n,f,hccfree
def array_collapse(x,z,genes):
    x.index=x.index.astype(str)
    z=z[z["Gene ID"].isin(genes)&z.ID.isin(x.index)]
    assert not z.ID.duplicated().any()
    selected=x.loc[z.ID];selected.index=z["Gene ID"].to_list()
    return selected.groupby(level=0).median()
def rna(cache):
    ch={};titles=[]
    with gzip.open(cache/"gse276114-metadata.gz","rt") as f:
        for l in f:
            if l.startswith("!series_matrix_table_begin"):break
            if l.startswith("!Sample_title"):titles=next(csv.reader([l],delimiter="\t"))[1:]
            if l.startswith("!Sample_characteristics_ch1"):
                p=next(csv.reader([l],delimiter="\t"));key=p[1].split(": ",1)[0]
                if key in ("disease","disease group"):ch[key]=[v.split(": ",1)[-1] for v in p[1:]]
    x=pd.read_csv(cache/"gse276114-counts.gz",sep="\t",index_col=0)
    assert len(titles)==177 and len(set(titles))==177 and x.columns.tolist()==titles
    assert not x.index.has_duplicates and np.isfinite(x.to_numpy()).all() and (x.to_numpy()>=0).all()
    return x,ch
def rnacpm(x,method):
    if method=="cpm":sf=x.sum(axis=0)/1e6
    else:
        positive=x.loc[(x>0).all(axis=1)]
        geo=np.exp(np.log(positive).mean(axis=1));sf=positive.div(geo,axis=0).median(axis=0)
        # match CPM's median library scaling; sensitivity uses comparable pseudocount
        sf=sf/sf.median()*(x.sum(axis=0)/1e6).median()
    return np.log2(x.div(sf,axis=1)+.5)
def score(g,sets):
    z=g.sub(g.mean(axis=1),axis=0).div(g.std(axis=1,ddof=1),axis=0)
    assert np.isfinite(z.to_numpy()).all()
    return pd.DataFrame({k:z.loc[sorted(v)].mean(axis=0) for k,v in sets.items()}).T
def results(g,sets,label,a,b,paired,inference,variant):
    s=score(g,sets);rows=[]
    for name in sets:
        if paired:
            d=np.array([s.loc[name, (i,"T")]-s.loc[name,(i,"N")] for i in a]);delta=d.mean()
            lo,hi,p=pdac.paired(d)[1:] if inference else (np.nan,)*3
            sens=(d.sum()-d)/(len(d)-1);min_loo,max_loo=sens.min(),sens.max()
        else:
            x=s.loc[name,a].to_numpy();y=s.loc[name,b].to_numpy();delta=y.mean()-x.mean()
            lo,hi,p=host.welch(x,y)[1:] if inference else (np.nan,)*3
            # leave one from either group; fixed scores, not new normalization
            sens=np.concatenate([y.mean()-(x.sum()-x)/(len(x)-1),(y.sum()-y)/(len(y)-1)-x.mean()])
            min_loo,max_loo=sens.min(),sens.max()
        rows.append((label,variant,name,len(sets[name]),len(a),len(a) if paired else len(b),delta,lo,hi,p,min_loo,max_loo))
    return rows
def run(out,offline):
    cache=host.fetch(HERE,offline);c14=host.fetch(host.HERE,offline);c15=host.fetch(pdac.HERE,offline)
    pathways=curated(cache/"reactome.tsv");mapping={};annotations={}
    for name,loc in [("571",c14/"gpl571.gz"),("570",c15/"gpl570.gz"),("6244",c15/"gpl6244.gz")]:
        mapping[name],annotations[name]=platform(host.anno(loc))
    x14,n14,f14,_=array_group(c14,"gse14323-GPL571")
    xext,ne,fe,free= array_group(cache,"gse6764")
    counts,ch=rna(cache)
    ids={i for i,s in mapping["571"].items() if s in counts.index and all(mapping[k].get(i)==s for k in ("570","6244"))}
    sets={k:v&ids for k,v in pathways.items()}
    sets["Duct-associated marker proxy"]={i for i in ids if mapping["571"][i] in DUCT}
    # coverage is independent of effect: require a mapped feature in every archived matrix.
    # paired loaders use the candidate symbols and enforce same ID in both cohorts.
    requested={k:[mapping["571"][i] for i in sorted(v)] for k,v in sets.items()}
    a,ai,_,an=pdac.load(c15,"gse28735",requested);b,bi,_,bn=pdac.load(c15,"gse15471",requested)
    fgenes=set().union(*sets.values());z14=array_collapse(x14,annotations["571"],fgenes);ze=array_collapse(xext,annotations["570"],fgenes)
    common={i for i in fgenes if i in z14.index and i in ze.index and ai.get(mapping["571"][i])==i and bi.get(mapping["571"][i])==i}
    # Exclude constants by pooled variance across the fixed comparison samples;
    # no gene is selected for a case-control direction or p-value.
    for e in ("CVH","MASLD"):
        cols=[c for c,k,t in zip(counts.columns,ch["disease"],ch["disease group"]) if k==e and t in ("F0-2","F4")]
        for method in ("cpm","median"):
            v=rnacpm(counts[cols],method).std(axis=1,ddof=1)
            common={i for i in common if v[mapping["571"][i]]>1e-12}
    common={i for i in common if z14.loc[i].std()>1e-12 and ze.loc[i].std()>1e-12
            and ze.loc[i,ne+free].std()>1e-12 and a.loc[mapping["571"][i]].std()>1e-12 and b.loc[mapping["571"][i]].std()>1e-12}
    sets={k:v&common for k,v in sets.items()}
    assert min(len(sets[k]) for k in PATHWAYS)>100 and len(sets["Duct-associated marker proxy"])>=3
    allids=sorted(set().union(*sets.values()))
    a.index=[ai[k] for k in a.index];b.index=[bi[k] for k in b.index]
    # Remove tiny marker-panel overlap from broad sets as a prespecified sensitivity.
    old=set(g for folder in ("014-hcv-host-fibrosis","015-pdac-paired") for z in json.loads((HERE.parent/folder/"panels.json").read_text()).values() for g in z)
    trim={k:{i for i in v if mapping["571"][i] not in old} if k in PATHWAYS else v for k,v in sets.items()}
    def rg(etiology,stage):
        return [c for c,e,s in zip(counts.columns,ch["disease"],ch["disease group"]) if e==etiology and s==stage]
    allrows=[]
    for variant,ss in [("primary",sets),("exclude_previous_markers",trim)]:
        allrows+=results(z14.loc[allids],ss,"Liver GSE14323 HCV cirrhosis vs normal",n14,f14,False,True,variant)
        allrows+=results(ze.loc[allids],ss,"Liver GSE6764 cirrhosis vs normal (mixed HCC context)",ne,fe,False,False,variant)
        # HCC-free subset uses scores standardized on those 13 samples only
        allrows+=results(ze.loc[allids,ne+free],ss,"Liver GSE6764 HCC-free cirrhosis vs normal",ne,free,False,False,variant)
        allrows+=results(a.loc[allids],ss,"PDAC GSE28735 matched",an,None,True,True,variant)
        allrows+=results(b.loc[allids],ss,"PDAC GSE15471 archived matched (QC unresolved)",bn,None,True,False,variant)
        for etio in ("CVH","MASLD"):
            early,late=rg(etio,"F0-2"),rg(etio,"F4")
            assert (len(early),len(late))==({"CVH":(13,58),"MASLD":(26,42)}[etio])
            rr=rnacpm(counts[early+late],"cpm").loc[[mapping["571"][i] for i in allids]];rr.index=allids
            allrows+=results(rr,ss,"Liver GSE276114 "+etio+" F4 vs F0-2",early,late,False,True,variant)
    for etio in ("CVH","MASLD"):
        early,late=rg(etio,"F0-2"),rg(etio,"F4")
        rr=rnacpm(counts[early+late],"median").loc[[mapping["571"][i] for i in allids]];rr.index=allids
        allrows+=results(rr,sets,"Liver GSE276114 "+etio+" F4 vs F0-2",early,late,False,True,"median_ratio_normalization")
    r=pd.DataFrame(allrows,columns=["cohort_contrast","variant","set","genes","group_a","group_b","delta_z","ci_low","ci_high","p","leave_one_out_min","leave_one_out_max"])
    r["q"]=np.nan
    for variant in r.variant.unique():
        i=(r.variant==variant)&r.p.notna();r.loc[i,"q"]=host.bh(r.loc[i,"p"])
    d=out/"results";d.mkdir(parents=True,exist_ok=True)
    r.to_csv(d/"cohort-scores.csv",index=False,float_format="%.10g")
    meta={k:{"source_members":len(pathways[k]) if k in PATHWAYS else len(DUCT),"common_members":len(v),"without_prior_markers":len(trim[k])} for k,v in sets.items()}
    (d/"coverage.json").write_text(json.dumps(meta,indent=2)+"\n")
    render(out,r);print(meta);print(r.query("variant=='primary'").to_string(index=False))
def render(out,r):
    os.environ.setdefault("MPLCONFIGDIR",str(out/".cache"/"mpl"));os.environ.setdefault("XDG_CACHE_HOME",str(out/".cache"))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family":"DejaVu Sans","svg.hashsalt":"dnalab-study-016","axes.spines.top":False,"axes.spines.right":False})
    d=out/"figures";d.mkdir(exist_ok=True)
    fig,ax=plt.subplots(figsize=(11,6),layout="constrained")
    p=r[r.variant=="primary"];labels=list(p.cohort_contrast.unique());sets=list(p["set"].unique());y=np.arange(len(labels))
    for i,(s,color) in enumerate(zip(sets,["#127C7B","#C45B32","#5872B0"])):
        z=p[p["set"]==s];a=z.delta_z.to_numpy();lo=z.ci_low.fillna(z.leave_one_out_min).to_numpy();hi=z.ci_high.fillna(z.leave_one_out_max).to_numpy()
        ax.errorbar(a,y+(i-1)*.23,xerr=[a-lo,hi-a],fmt="o",capsize=2,color=color,label=s)
    ax.set_yticks(y,labels,fontsize=9);ax.invert_yaxis();ax.axvline(0,color="#667085",lw=.8);ax.grid(axis="x",alpha=.2);ax.legend(frameon=False,loc="lower right",fontsize=9)
    ax.set_xlabel("Within-cohort standardized score difference (not cross-cohort effect size)")
    fig.suptitle("Host tissue-expression consistency across fibrosis and PDAC\nBars: pointwise CI for inference cohorts; fixed-score leave-one-out range for descriptive cohorts",weight="bold",fontsize=13)
    fig.savefig(d/"cohort-comparison.svg",bbox_inches="tight",metadata={"Date":None});plt.close(fig)
    fig,axs=plt.subplots(1,2,figsize=(11,4.3),layout="constrained")
    for ax,etio in zip(axs,("CVH","MASLD")):
        for variant,shift,color in [("primary",-.13,"#127C7B"),("median_ratio_normalization",.13,"#C45B32")]:
            z=r[(r.variant==variant)&r.cohort_contrast.str.contains("GSE276114 "+etio)]
            delta=z.delta_z.to_numpy()
            ax.errorbar(delta,np.arange(len(z))+shift,xerr=[delta-z.ci_low,z.ci_high-delta],fmt="o",capsize=3,color=color,label="CPM" if variant=="primary" else "Median ratio")
        ax.set_yticks(range(3),sets,fontsize=9);ax.invert_yaxis();ax.axvline(0,color="#667085",lw=.8)
        ax.set_xlabel("Within-cohort standardized score difference")
        ax.set_title(etio+" · F4 vs F0–2",loc="left",weight="bold");ax.grid(axis="x",alpha=.2);ax.legend(frameon=False)
    fig.suptitle("Normalization sensitivity in independent fibrosis-stage RNA-seq\nPointwise 95% intervals; no normalization is ground truth",weight="bold",fontsize=13)
    fig.savefig(d/"normalization-sensitivity.svg",bbox_inches="tight",metadata={"Date":None});plt.close(fig)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--offline",action="store_true");p.add_argument("--output",type=Path,default=HERE);a=p.parse_args();run(a.output,a.offline)
