#!/usr/bin/env python3
"""Paired liver host-expression audit, not a treatment-effect or response predictor."""
from pathlib import Path
import argparse,csv,gzip,importlib.util,itertools,json,os,re,sqlite3,tarfile,tempfile
import numpy as np,pandas as pd
from scipy import stats
HERE=Path(__file__).resolve().parent
def module(n,folder):
    s=importlib.util.spec_from_file_location(n,HERE.parent/folder/"analyze.py");m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
host=module("host","014-hcv-host-fibrosis");shared=module("shared","016-shared-tissue-signals")
MARKERS={"Hepatocyte-associated":["ALB","TTR","APOA1","CPS1","HNF4A","ASGR1"],"Duct-associated":["KRT7","KRT19","EPCAM","SOX9"]}
def probe_map(path):
    member="hugene20sttranscriptcluster.db/inst/extdata/hugene20sttranscriptcluster.sqlite"
    # Read only the single named SQLite payload; do not execute package code.
    with tarfile.open(path,"r:gz") as f,tempfile.NamedTemporaryFile(suffix=".sqlite") as dbfile:
        dbfile.write(f.extractfile(member).read());dbfile.flush()
        with sqlite3.connect("file:"+dbfile.name+"?mode=ro",uri=True) as db:
            z=pd.read_sql_query("SELECT probe_id, gene_id FROM probes WHERE is_multiple=0 AND gene_id IS NOT NULL",db)
    g=z.groupby("probe_id").gene_id.nunique();z=z[z.probe_id.map(g)==1].drop_duplicates()
    return z
def hcv(cache):
    x,h,ch=host.read_matrix(cache/"gse70779.gz",{"!Sample_geo_accession","!Sample_title","!Sample_source_name_ch1","treatment time","paired mate"})
    d={}
    for i,(c,t,s) in enumerate(zip(x.columns,h["!Sample_title"],h["!Sample_source_name_ch1"])):
        m=re.fullmatch(r"paired liver biopsy (PRE|EOT) treatment rep (\d+)",t);assert m and s==t
        time=m[1];assert time==ch["treatment time"][i]
        mate=re.fullmatch(r"sample (\d+)",ch["paired mate"][i])[1]
        assert m[2] not in d
        d[m[2]]=(time,mate,c)
    pairs=[]
    for k,(time,mate,c) in d.items():
        assert d[mate][1]==k and d[mate][0]!=time
        if time=="PRE":pairs.append((c,d[mate][2]))
    assert len(pairs)==9 and len(d)==18
    x.index=x.index.astype(str);z=probe_map(cache/"hugene20st.tar.gz")
    z=z[z.probe_id.isin(x.index)];q=x.loc[z.probe_id];q.index=z.gene_id.to_list()
    return q.groupby(level=0).median(),pairs
def masld(cache):
    h={};ch={}
    for l in gzip.open(cache/"gse175448-metadata.gz","rt"):
        if l.startswith("!series_matrix_table_begin"):break
        if l.startswith("!Sample_title"):h["title"]=next(csv.reader([l],delimiter="\t"))[1:]
        if l.startswith("!Sample_description"):h["desc"]=next(csv.reader([l],delimiter="\t"))[1:]
        if l.startswith("!Sample_characteristics_ch1"):
            p=next(csv.reader([l],delimiter="\t"));key=p[1].split(": ",1)[0]
            if key in ("timing of biopsy","fibrosis improvement"):ch[key]=[x.split(": ",1)[-1] for x in p[1:]]
    labels={}
    for t,d,time,r in zip(h["title"],h["desc"],ch["timing of biopsy"],ch["fibrosis improvement"]):
        m=re.fullmatch(r"(\d+-\d+)_(drugA|placeboB|placeboC)_(Baseline|Year_1)",d)
        label,arm,visit=m.groups()
        assert time=={"Baseline":"pre-treatment","Year_1":"post-treatment"}[visit]
        if visit=="Baseline":assert r=="NA: pre-treatment"
        else:assert r in ("improved","not_improved")
        k=labels.setdefault(label,{})
        assert visit not in k;k[visit]=(t,arm,r)
    pairs=[];groups=[];arms=[]
    for item in labels.values():
        pre,post=item["Baseline"],item["Year_1"];assert pre[1]==post[1]
        pairs.append((pre[0],post[0]));groups.append(post[2]);arms.append(post[1])
    assert len(pairs)==19 and len(h["title"])==38 and len(set(h["title"]))==38
    # Metadata counts only. Never expose sample IDs or compare treatment-arm efficacy.
    qc={"paired_subjects":len(pairs),"post_label_improved":groups.count("improved"),"post_label_not_improved":groups.count("not_improved"),
        "drugA_coded_pairs":arms.count("drugA"),"placebo_coded_pairs":sum(a.startswith("placebo") for a in arms),
        "series_summary_improved":10,"series_summary_not_improved":9}
    raw=pd.read_csv(cache/"gse175448-counts.gz",sep="\t",low_memory=False)
    cols=h["title"];assert set(cols)==set(c for c in raw if c.startswith("TBRT"))
    full=raw[cols];assert (full.to_numpy()>=0).all() and np.isfinite(full.to_numpy()).all()
    names=raw.gene_name;mask=(raw.gene_type=="protein_coding")&names.notna()&~names.duplicated(keep=False)
    x=full.loc[mask].copy();x.index=names[mask]
    return full,x,pairs,np.array(groups),qc
def linked_scores(x,pairs,sets,groups,label,variant,infer):
    s=shared.score(x,sets)
    rows=[]
    for k in sets:
        d=np.array([s.loc[k,b]-s.loc[k,a] for a,b in pairs])
        subsets={"all_pairs":np.ones(len(d),bool)}
        if groups is not None:
            subsets["deposited_improved"]=groups=="improved";subsets["deposited_not_improved"]=groups=="not_improved"
        for name,keep in subsets.items():
            q=d[keep];n=len(q);m=q.mean();loo=(q.sum()-q)/(n-1)
            if infer:
                se=q.std(ddof=1)/np.sqrt(n);ci=stats.t.ppf(.975,n-1)*se
                signs=np.array(list(itertools.product([-1,1],repeat=n)))
                p=float(np.mean(np.abs(signs@q/n)>=abs(m)-1e-12));lo=m-ci;hi=m+ci
            else:p=lo=hi=np.nan
            rows.append((label,variant,name,k,len(sets[k]),n,m,lo,hi,p,loo.min(),loo.max()))
    return rows
def rnascale(full,x,mode):
    if mode=="cpm":fac=full.sum(axis=0)/1e6
    else:
        a=full.loc[(full>0).all(axis=1)];geo=np.exp(np.log(a).mean(axis=1))
        fac=a.div(geo,axis=0).median(axis=0);fac=fac/fac.median()*(full.sum(axis=0)/1e6).median()
    return np.log2(x.div(fac,axis=1)+.5)
def run(out,offline):
    c=host.fetch(HERE,offline);c15=host.fetch(shared.pdac.HERE,offline);c16=host.fetch(shared.HERE,offline)
    ids=shared.curated(c16/"reactome.tsv")["ECM organization"]
    mapping,_=shared.platform(host.anno(c15/"gpl570.gz"))
    h,pairs=hcv(c);full,m,mpairs,groups,qc=masld(c)
    mm=rnascale(full,m,"cpm");mm2=rnascale(full,m,"median")
    common={i for i in mapping if i in h.index and mapping[i] in mm.index and h.loc[i].std()>1e-12 and mm.loc[mapping[i]].std()>1e-12 and mm2.loc[mapping[i]].std()>1e-12}
    sets={"ECM organization":ids&common}
    sets.update({k:{i for i in common if mapping[i] in v} for k,v in MARKERS.items()})
    assert len(sets["ECM organization"])>=100 and min(len(sets[k]) for k in MARKERS)>=3
    g=sorted(set().union(*sets.values()));h=h.loc[g]
    def subset(x):
        z=x.loc[[mapping[i] for i in g]].copy();z.index=g;return z
    rows=linked_scores(h,pairs,sets,None,"HCV liver PRE to end of treatment","primary",True)
    rows+=linked_scores(h.rank(axis=1),pairs,sets,None,"HCV liver PRE to end of treatment","rank_transform",True)
    rows+=linked_scores(subset(mm),mpairs,sets,groups,"Nonviral fibrosis baseline to year one","primary",False)
    rows+=linked_scores(subset(mm2),mpairs,sets,groups,"Nonviral fibrosis baseline to year one","median_ratio",False)
    r=pd.DataFrame(rows,columns=["source","variant","subset","set","genes","pairs","delta_z","ci_low","ci_high","sign_flip_p","leave_one_out_min","leave_one_out_max"])
    r["q"]=np.nan
    for v in r.variant.unique():
        i=(r.variant==v)&r.sign_flip_p.notna();r.loc[i,"q"]=host.bh(r.loc[i,"sign_flip_p"])
    d=out/"results";d.mkdir(exist_ok=True,parents=True);r.to_csv(d/"paired-scores.csv",index=False,float_format="%.10g")
    (d/"metadata-audit.json").write_text(json.dumps(qc,indent=2)+"\n")
    (d/"coverage.json").write_text(json.dumps({k:len(v) for k,v in sets.items()},indent=2)+"\n")
    render(out,r);print(qc);print(r.to_string(index=False))
def render(out,r):
    os.environ.setdefault("MPLCONFIGDIR",str(out/".cache"/"mpl"));os.environ.setdefault("XDG_CACHE_HOME",str(out/".cache"))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family":"DejaVu Sans","svg.hashsalt":"dnalab-020","axes.spines.top":False,"axes.spines.right":False})
    d=out/"figures";d.mkdir(exist_ok=True)
    fig,axs=plt.subplots(1,2,figsize=(12,4.6),layout="constrained")
    z=r[(r.variant=="primary")&r.source.str.startswith("HCV")];v=z.delta_z.to_numpy();y=np.arange(len(z))
    axs[0].errorbar(v,y,xerr=[v-z.ci_low,z.ci_high-v],fmt="o",capsize=3,color="#127C7B")
    axs[0].set_yticks(y,z["set"],fontsize=9);axs[0].invert_yaxis();axs[0].set_title("9 HCV liver pairs · immediate end of treatment",loc="left",fontsize=10,weight="bold")
    axs[0].set_xlabel("Mean paired score change (pointwise 95% t CI)")
    for subset,shift,color,label in [("all_pairs",-.22,"#127C7B","All 19 archived pairs"),("deposited_improved",0,"#5872B0","7 improved-label pairs"),("deposited_not_improved",.22,"#C45B32","12 not-improved-label pairs")]:
        z=r[(r.variant=="primary")&r.source.str.startswith("Nonviral")&(r.subset==subset)]
        v=z.delta_z.to_numpy();axs[1].errorbar(v,y+shift,xerr=[v-z.leave_one_out_min,z.leave_one_out_max-v],fmt="o",capsize=2,color=color,label=label)
    axs[1].set_yticks(y,z["set"],fontsize=9);axs[1].invert_yaxis();axs[1].legend(frameon=False,fontsize=8)
    axs[1].set_title("19 nonviral liver pairs · year one, labels discordant",loc="left",fontsize=10,weight="bold")
    axs[1].set_xlabel("Mean paired score change (leave-one-pair-out range)")
    for ax in axs:ax.axvline(0,color="#667085",lw=.8);ax.grid(axis="x",alpha=.2)
    fig.suptitle("Longitudinal host liver expression · clinical endpoints remain distinct\nNo causal treatment comparison; scores standardized separately",weight="bold",fontsize=13)
    fig.savefig(d/"paired-host-scores.svg",metadata={"Date":None},bbox_inches="tight");plt.close(fig)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--offline",action="store_true");p.add_argument("--output",type=Path,default=HERE);a=p.parse_args();run(a.output,a.offline)
