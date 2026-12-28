#!/usr/bin/env python3
"""Observational human muscle aging, with aggregate sex-adjusted score estimates."""
from pathlib import Path
import argparse,csv,gzip,importlib.util,json,os
import numpy as np,pandas as pd
from scipy import stats
HERE=Path(__file__).resolve().parent
def module(n,folder):
    s=importlib.util.spec_from_file_location(n,HERE.parent/folder/"analyze.py");m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
host=module("host","014-hcv-host-fibrosis");shared=module("shared","016-shared-tissue-signals")
SETS={"ECM organization":"R-HSA-1474244","Innate immune system":"R-HSA-168249","Respiratory electron transport":"R-HSA-611105"}
def curated(path):
    inv={v:k for k,v in SETS.items()};z={k:set() for k in SETS}
    for l in path.open():
        p=l.rstrip("\n").split("\t")
        if len(p)==6 and p[5]=="Homo sapiens" and p[1] in inv and p[0].isdigit():z[inv[p[1]]].add(p[0])
    return z
def rnaseq(cache):
    h={};ch={}
    for l in gzip.open(cache/"gse164471-metadata.gz","rt"):
        if l.startswith("!series_matrix_table_begin"):break
        if l.startswith("!Sample_title"):h["title"]=next(csv.reader([l],delimiter="\t"))[1:]
        elif l.startswith("!Sample_characteristics_ch1"):
            p=next(csv.reader([l],delimiter="\t"));k=p[1].split(": ")[0]
            if k in ("age","gender","tissue"):ch[k]=[v.split(": ",1)[-1] for v in p[1:]]
    p=pd.read_csv(cache/"gse164471-counts.gz",low_memory=False)
    cols=[x+"_COUNT" for x in h["title"]]
    assert len(cols)==53 and set(cols)==set(c for c in p.columns if c.endswith("_COUNT"))
    assert set(ch["tissue"])=={"Vastus lateralis"} and set(ch["gender"])=={"F","M"}
    assert len(set(h["title"]))==53
    # Full count denominator; only uniquely named protein-coding genes for score mapping.
    full=p[cols];assert np.isfinite(full.to_numpy()).all() and (full.to_numpy()>=0).all()
    names=p["HG19en82 Gene Name"];valid=(p["HG19en82 Gene Biotype"]=="protein_coding")&names.notna()&~names.duplicated(keep=False)
    x=full.loc[valid].copy();x.index=names[valid]
    age=np.asarray(ch["age"],float);sex=np.asarray(ch["gender"])=="M"
    return full,x,age,sex
def array_data(cache,key):
    x,h,ch=host.read_matrix(cache/(key+".gz"),{"!Sample_geo_accession","!Sample_title","!Sample_source_name_ch1","gender","age group","Sex","Age(yrs.)"})
    if key=="gse38718":
        age=np.asarray(ch["age group"])=="Older";sex=np.asarray(ch["gender"])=="Male"
        assert len(age)==22 and age.sum()==8 and sex.sum()==11
        return x,age.astype(float),sex
    age=np.asarray(ch["Age(yrs.)"],float);sex=np.asarray(ch["Sex"])=="Male"
    keep=(age>=20)&(np.asarray(h["!Sample_source_name_ch1"])=="Skeletal muscle taken from rectus abdominis")
    assert keep.sum()>=55
    return np.log2(x.loc[:,keep]+1),age[keep],sex[keep]
def hc3(y,age,sex,adjust=True):
    y=np.asarray(y);age=np.asarray(age,float)
    X=np.column_stack([np.ones(len(y)),age,sex.astype(float)]) if adjust else np.column_stack([np.ones(len(y)),age])
    n,p=X.shape;assert np.linalg.matrix_rank(X)==p
    inv=np.linalg.inv(X.T@X);beta=inv@X.T@y
    resid=y-X@beta;hat=np.sum((X@inv)*X,axis=1)
    cov=inv@X.T@((resid/(1-hat))[:,None]**2*X)@inv
    se=np.sqrt(cov[1,1]);df=n-p;crit=stats.t.ppf(.975,df);pv=2*stats.t.sf(abs(beta[1]/se),df)
    return float(beta[1]),float(beta[1]-crit*se),float(beta[1]+crit*se),float(pv)
def normalize(full,x,method):
    if method=="cpm":sf=full.sum(axis=0)/1e6
    else:
        positive=full.loc[(full>0).all(axis=1)];geo=np.exp(np.log(positive).mean(axis=1))
        sf=positive.div(geo,axis=0).median(axis=0);sf=sf/sf.median()*(full.sum(axis=0)/1e6).median()
    return np.log2(x.div(sf,axis=1)+.5)
def run(out,offline):
    c=host.fetch(HERE,offline);c15=host.fetch(shared.pdac.HERE,offline);c16=host.fetch(shared.HERE,offline)
    source=curated(c16/"reactome.tsv");mapping,z=shared.platform(host.anno(c15/"gpl570.gz"))
    full,x,age,sex=rnaseq(c);a,ay,asex=array_data(c,"gse38718");b,by,bsex=array_data(c,"gse5086")
    ids={i for v in source.values() for i in v if i in mapping and mapping[i] in x.index}
    a=shared.array_collapse(a,z,ids);b=shared.array_collapse(b,z,ids)
    xx=normalize(full,x,"cpm");yy=normalize(full,x,"median")
    common={i for i in ids if i in a.index and i in b.index and a.loc[i].std()>1e-12 and b.loc[i].std()>1e-12 and xx.loc[mapping[i]].std()>1e-12 and yy.loc[mapping[i]].std()>1e-12}
    sets={k:v&common for k,v in source.items()};assert min(map(len,sets.values()))>=70
    common=sorted(set().union(*sets.values()))
    def subset(m):
        z=m.loc[[mapping[i] for i in common]].copy();z.index=common;return z
    scenarios=[("GSE164471 healthy vastus lateralis","per decade",subset(xx),age/10,sex),
               ("GSE38718 resting biceps","older vs young",a.loc[common],ay,asex),
               ("GSE5086 surgical rectus abdominis adults","per decade",b.loc[common],by/10,bsex)]
    rows=[]
    for cohort,unit,m,v,s in scenarios:
        scores=shared.score(m,sets)
        for method in ("sex_adjusted","unadjusted"):
            for k in sets:rows.append((cohort,unit,method,k,len(v),len(sets[k]),*hc3(scores.loc[k],v,s,method=="sex_adjusted")))
    sm=shared.score(subset(yy),sets)
    for k in sets:rows.append((scenarios[0][0],"per decade","median_ratio_sex_adjusted",k,len(age),len(sets[k]),*hc3(sm.loc[k],age/10,sex)))
    r=pd.DataFrame(rows,columns=["cohort","unit","variant","set","samples","genes","beta_z","ci_low","ci_high","p"]);r["q"]=np.nan
    for v in r.variant.unique():
        i=r.variant==v;r.loc[i,"q"]=host.bh(r.loc[i,"p"])
    d=out/"results";d.mkdir(parents=True,exist_ok=True)
    r.to_csv(d/"age-associations.csv",index=False,float_format="%.10g")
    (d/"coverage.json").write_text(json.dumps({k:{"source_genes":len(source[k]),"common_genes":len(v)} for k,v in sets.items()},indent=2)+"\n")
    render(out,r);print(r.to_string(index=False))
def render(out,r):
    os.environ.setdefault("MPLCONFIGDIR",str(out/".cache"/"mpl"));os.environ.setdefault("XDG_CACHE_HOME",str(out/".cache"))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family":"DejaVu Sans","svg.hashsalt":"dnalab-study-018","axes.spines.top":False,"axes.spines.right":False})
    d=out/"figures";d.mkdir(exist_ok=True)
    fig,axs=plt.subplots(1,3,figsize=(13,4.6),layout="constrained");p=r[r.variant=="sex_adjusted"]
    for ax,(cohort,x) in zip(axs,p.groupby("cohort",sort=False)):
        v=x.beta_z.to_numpy();y=np.arange(len(x))
        ax.errorbar(v,y,xerr=[v-x.ci_low,x.ci_high-v],fmt="o",capsize=3,color="#127C7B")
        ax.axvline(0,color="#667085",lw=.8);ax.grid(axis="x",alpha=.2);ax.set_yticks(y,x["set"],fontsize=8);ax.invert_yaxis()
        ax.set_title(cohort.replace(" ","\n",1)+" · n="+str(x.samples.iloc[0]),fontsize=10,weight="bold");ax.set_xlabel(x.unit.iloc[0]+" (score difference)")
    fig.suptitle("Human muscle aging · adjusted observational associations\nPointwise HC3 95% intervals; separate tissues, age contrasts, and procurement contexts",weight="bold",fontsize=13)
    fig.savefig(d/"age-associations.svg",metadata={"Date":None},bbox_inches="tight");plt.close(fig)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--offline",action="store_true");p.add_argument("--output",type=Path,default=HERE);a=p.parse_args();run(a.output,a.offline)
