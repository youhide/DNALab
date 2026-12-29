import argparse,hashlib,json,re
from pathlib import Path
from urllib.request import urlopen
import numpy as np
import pandas as pd
from scipy.spatial.distance import jensenshannon
ROOT=Path(__file__).resolve().parent

def checked(cache,offline):
    m=json.loads((ROOT/"sources.json").read_text());p=cache/"shared.txt.gz"
    if not p.exists():
        if offline:raise FileNotFoundError(p)
        cache.mkdir(parents=True,exist_ok=True)
        b=urlopen(m["url"],timeout=60).read()
        if hashlib.sha256(b).hexdigest()!=m["sha256"]:raise ValueError("hash")
        p.write_bytes(b)
    if hashlib.sha256(p.read_bytes()).hexdigest()!=m["sha256"]:raise ValueError("hash")
    x=pd.read_csv(p,sep="\t",index_col=0)
    if not x.index.is_unique or x.index.hasnans or not x.columns.is_unique or not np.isfinite(x.to_numpy()).all() or (x<0).any().any() or not np.all(x.to_numpy()==x.to_numpy().astype(np.int64)):raise ValueError("invalid matrix")
    return x

def proportions(x):
    sums=x.sum(axis=0)
    if np.any(sums<=0):raise ValueError("zero sample")
    return x/sums

def median_ratio(x):
    m=x>0;allpos=m.all(axis=1)
    if not allpos.any():raise ValueError("no positive reference genes")
    geo=np.exp(np.log(x[allpos]).mean(axis=1))
    sf=np.median(x[allpos]/geo[:,None],axis=0)
    return np.log2(x/sf+1)

def distance(x,y,method):
    if method=="js":return float(jensenshannon(x,y,base=2))
    if method=="hellinger":return float(np.linalg.norm(np.sqrt(x)-np.sqrt(y))/np.sqrt(2))
    return float(np.sqrt(np.mean((x-y)**2)))

def summarize(vals):
    return dict(mean=float(np.mean(vals)),median=float(np.median(vals)),minimum=float(np.min(vals)),maximum=float(np.max(vals)))

def analyze(x):
    groups={}
    for c in x.columns:
        m=re.fullmatch(r"(aco|mus)(0|7|14)\.\d+",c)
        if not m:raise ValueError("column")
        groups.setdefault((m[1],int(m[2])),[]).append(c)
    assert {k:len(v) for k,v in groups.items()}=={("aco",0):4,("aco",7):4,("aco",14):4,("mus",0):3,("mus",7):4,("mus",14):4}
    results=[]
    for species in ("aco","mus"):
        labels=[c for day in (0,7,14) for c in groups[species,day]]
        n0=len(groups[species,0]);data=x[labels].to_numpy(float)
        p=proportions(data)
        transforms={"js":p,"hellinger":p,"log_cpm":np.log2(p*1e6+1),"median_ratio_log":median_ratio(data)}
        for m,t in transforms.items():
            ctrl=t[:,:n0];center=ctrl.mean(axis=1)
            abc=[distance(ctrl[:,i],np.delete(ctrl,i,axis=1).mean(axis=1),m) for i in range(n0)]
            d7=[distance(t[:,i],center,m) for i in range(n0,n0+4)]
            d14=[distance(t[:,i],center,m) for i in range(n0+4,n0+8)]
            delta=float(np.mean(d14)-np.mean(d7))
            loo=[]
            for j in range(n0):
                c=np.delete(ctrl,j,axis=1).mean(axis=1)
                loo.append(float(np.mean([distance(t[:,i],c,m) for i in range(n0+4,n0+8)])-np.mean([distance(t[:,i],c,m) for i in range(n0,n0+4)])))
            results.append(dict(species=species,method=m,baseline_loo=abc,day7=d7,day14=d14,baseline_summary=summarize(abc),day7_summary=summarize(d7),day14_summary=summarize(d14),delta_14_minus_7=delta,leave_one_baseline_deltas=loo,day14_less_than_day7_pair_comparisons=sum(a<b for a in d14 for b in d7)))
    return dict(features=len(x),samples=len(x.columns),counts_per_group={f"{k[0]}_{k[1]}":len(v) for k,v in groups.items()},results=results)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--cache",type=Path,required=True);p.add_argument("--offline",action="store_true");args=p.parse_args()
    d=analyze(checked(args.cache,args.offline));(ROOT/"results"/"summary.json").write_text(json.dumps(d,indent=2)+"\n")
    for r in d["results"]:print(r["species"],r["method"],r["day7_summary"]["mean"],r["day14_summary"]["mean"],r["delta_14_minus_7"],r["leave_one_baseline_deltas"],r["day14_less_than_day7_pair_comparisons"])
