"""Aggregate distance audit across two existing archival cohorts."""
import argparse
import importlib.util
import itertools
import json
from pathlib import Path
from urllib.request import urlopen
import numpy as np

ROOT = Path(__file__).resolve().parent

def previous(name):
    spec = importlib.util.spec_from_file_location(name, ROOT.parent/name/"analyze.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module

def components(x, b):
    if min(len(x), len(b)) < 2:
        raise ValueError("Need at least two libraries in each group")
    if x.ndim != 2 or b.ndim != 2 or x.shape[1] != b.shape[1] or not np.isfinite(x).all() or not np.isfinite(b).all():
        raise ValueError("Invalid features")
    center, ref = x.mean(axis=0), b.mean(axis=0)
    c = np.mean((center-ref)**2)
    v = np.mean((x-center)**2)
    vb = np.mean((b-ref)**2)
    m = np.mean((x-ref)**2)
    u = c-v/(len(x)-1)-vb/(len(b)-1)
    if not np.isclose(m,c+v,rtol=1e-12,atol=1e-12):
        raise AssertionError("M decomposition")
    return np.array([m,c,u,v])

def pairwise_u(x,b):
    # Independent algebraic form, using all distinct ordered within-group pairs.
    p = x.shape[1]
    xx,bb = x@x.T,b@b.T
    return ((xx.sum()-np.trace(xx))/(len(x)*(len(x)-1)) +
            (bb.sum()-np.trace(bb))/(len(b)*(len(b)-1)) -
            2*np.mean(x@b.T))/p

def audit(name, transform, groups):
    high = np.ones(groups["Aco"][0].shape[1],dtype=bool)
    for group in groups.values():
        ref = group[0].mean(axis=0)
        high &= ref>=np.median(ref)
    rows = []
    keys = ["specimen_ms","centroid_ms","adjusted_ms","dispersion"]
    for subset,select in [("all",np.ones_like(high)),("baseline-high",high)]:
        for species, group in groups.items():
            b,a,c = [group[d][:,select] for d in (0,7,14)]
            first,last = components(a,b),components(c,b)
            # Independent pairwise identity check on real matrices too.
            for x,result in [(a,first),(c,last)]:
                if not np.isclose(pairwise_u(x,b),result[2],atol=1e-10,rtol=1e-10):
                    raise AssertionError("U identity")
            shifts = []
            for i,j,k in itertools.product(range(len(b)),range(len(a)),range(len(c))):
                ref=np.delete(b,i,axis=0)
                shifts.append(components(np.delete(c,k,axis=0),ref)-components(np.delete(a,j,axis=0),ref))
            z=np.array(shifts)
            rows.append(dict(cohort=name,transform=transform,subset=subset,species=species,
                features=int(select.sum()),n=[len(b),len(a),len(c)],day7=dict(zip(keys,first.tolist())),
                day14=dict(zip(keys,last.tolist())),delta=dict(zip(keys,(last-first).tolist())),
                omission_count=len(z),omissions={key:dict(min=float(z[:,i].min()),max=float(z[:,i].max()),
                    negative=int((z[:,i]<-1e-12).sum()),zero=int((abs(z[:,i])<=1e-12).sum()),positive=int((z[:,i]>1e-12).sum()))
                    for i,key in enumerate(keys)}))
    return rows

def run(cache,offline):
    rna=previous("030-spiny-mouse-skin-context")
    array=previous("034-skin-recovery-platform-audit")
    x=rna.checked(cache,offline)
    if x.shape!=(14548,23):
        raise ValueError("RNA matrix dimensions")
    groups={m:{} for m in ["logCPM","median ratio"]}
    for s in ["aco","mus"]:
        cols=[col for d in (0,7,14) for col in x if col.startswith(f"{s}{d}.")]
        y=x[cols].to_numpy(float)
        days=np.array([int(col.split(".")[0][3:]) for col in cols])
        if [int((days==d).sum()) for d in (0,7,14)]!=([4,4,4] if s=="aco" else [3,4,4]):
            raise ValueError("RNA sample counts")
        for m,t in [("logCPM",np.log2(rna.proportions(y)*1e6+1)),("median ratio",rna.median_ratio(y))]:
            groups[m][s.title()]={d:t[:,days==d].T for d in (0,7,14)}
    path=cache/"GSE74387_series_matrix.txt.gz"
    if not path.exists():
        if offline: raise FileNotFoundError(path)
        cache.mkdir(parents=True,exist_ok=True)
        path.write_bytes(urlopen(array.URL,timeout=60).read())
    y,g=array.load(path)
    rows=audit("GSE74387","RMA",{s:{d:y[indices] for d,indices in ds.items()} for s,ds in g.items()})
    for m, group in groups.items():
        rows.extend(audit("GSE113081",m,group))
    return {"rows":rows,"data_sources":[{"accession":"GSE74387","sha256":array.SHA},{"accession":"GSE113081","sha256":json.loads((rna.ROOT/"sources.json").read_text())["sha256"]}]}

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--cache",required=True,type=Path)
    p.add_argument("--offline",action="store_true")
    p.add_argument("--output",type=Path,default=ROOT/"results.json")
    args=p.parse_args()
    args.output.write_text(json.dumps(run(args.cache,args.offline),indent=2,allow_nan=False)+"\n")
