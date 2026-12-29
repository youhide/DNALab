"""Audit the two published time-matched likelihood-ratio result tables."""
import argparse, hashlib, json
from pathlib import Path
from urllib.request import urlopen
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parent

def bh(p):
    p=np.asarray(p,dtype=float)
    if p.ndim!=1 or not len(p) or not np.isfinite(p).all() or np.any((p<0)|(p>1)):
        raise ValueError("invalid p-values")
    order=np.argsort(p,kind="stable")
    rank=np.arange(1,len(p)+1)
    q=np.empty_like(p)
    q[order]=np.minimum(1,np.minimum.accumulate((p[order]*len(p)/rank)[::-1])[::-1])
    return q

def validate(d):
    if d.target_id.isna().any() or d.target_id.duplicated().any():raise ValueError("invalid target ID")
    p,q,t=[d[c].to_numpy(float) for c in ("pval","qval","test_stat")]
    if not np.isfinite(t).all() or not np.isfinite(q).all() or np.any((q<0)|(q>1)):raise ValueError("invalid results")
    error=float(np.max(np.abs(bh(p)-q)))
    if error>=1e-10:raise ValueError("BH mismatch")
    if not np.all(p[t<0]==1):raise ValueError("negative test statistic not paired with p=1")
    return dict(tested=len(d),bh_max_error=error,negative_stat=int(sum(t<0)),q05=int(sum(q<=.05)))

def checked(cache, m, offline):
    p=cache/m["name"]
    if not p.exists():
        if offline:raise FileNotFoundError(p)
        cache.mkdir(parents=True,exist_ok=True)
        b=urlopen(m["url"],timeout=60).read()
        if hashlib.sha256(b).hexdigest()!=m["sha256"]:raise ValueError("source checksum")
        p.write_bytes(b)
    if hashlib.sha256(p.read_bytes()).hexdigest()!=m["sha256"]:raise ValueError("source checksum")
    return pd.read_csv(p)

def top_ids(d, q, k):
    x=d.sort_values([q,"target_id"],kind="stable")
    return set(x.target_id.iloc[:k]),bool(x[q].iloc[k-1]==x[q].iloc[k])

def analyze(a,b):
    qa,qb=validate(a),validate(b)
    j=a.merge(b,on="target_id",suffixes=("_1","_24"),validate="one_to_one")
    thresholds=[]
    for q in (.01,.025,.05,.1,.2):
        x=j.qval_1<=q;y=j.qval_24<=q
        union=int(sum(x|y));both=int(sum(x&y))
        thresholds.append(dict(q=q,one_hour=int(sum(x)),twentyfour_hour=int(sum(y)),both=both,only_one=int(sum(x&~y)),only_twentyfour=int(sum(y&~x)),jaccard=both/union if union else None,one_hour_sig_untested_other=int(sum(a.qval<=q)-sum(x)),twentyfour_hour_sig_untested_other=int(sum(b.qval<=q)-sum(y))))
    ranks=[]
    for k in (100,250,500,1000):
        x,tx=top_ids(j,"pval_1",k);y,ty=top_ids(j,"pval_24",k)
        ranks.append(dict(k=k,both=len(x&y),fraction=len(x&y)/k,boundary_tie_1=tx,boundary_tie_24=ty))
    return dict(one_hour=qa,twentyfour_hour=qb,common=len(j),only_tested_1=len(a)-len(j),only_tested_24=len(b)-len(j),spearman_p=float(j.pval_1.corr(j.pval_24,method="spearman")),thresholds=thresholds,ranks=ranks)

if __name__=="__main__":
    cli=argparse.ArgumentParser();cli.add_argument("--cache",type=Path,required=True);cli.add_argument("--offline",action="store_true");cli.add_argument("--output",type=Path,default=ROOT/"results");args=cli.parse_args()
    m={x["name"]:x for x in json.loads((ROOT/"sources.json").read_text())}
    d=analyze(*[checked(args.cache,m["SleuthTable_"+t+".csv"],args.offline) for t in ("1hr","24hr")])
    args.output.mkdir(parents=True,exist_ok=True);(args.output/"summary.json").write_text(json.dumps(d,indent=2,allow_nan=False)+"\n");print(json.dumps(d,indent=2))
