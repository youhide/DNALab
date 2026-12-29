"""Descriptive aggregate expression-distance audit on archival lizard libraries."""
import argparse,csv,gzip,hashlib,json,tarfile
from pathlib import Path
from urllib.request import urlopen
import numpy as np
from scipy.io import mmread
from scipy.spatial.distance import jensenshannon
ROOT=Path(__file__).resolve().parent
SAMPLES=dict(zip(("D0","D1","D3","D7","D14O","D14R","D21O","D21R","D28O","D28R"),range(7476129,7476139)))

def get(cache,offline):
    m=json.loads((ROOT/"sources.json").read_text());p=cache/"GSE234876_RAW.tar"
    if not p.exists():
        if offline:raise FileNotFoundError(p)
        cache.mkdir(parents=True,exist_ok=True)
        with urlopen(m["url"],timeout=120) as src,p.open("wb") as dst:
            while b:=src.read(1024*1024):dst.write(b)
    with p.open("rb") as f:
        if hashlib.file_digest(f,"sha256").hexdigest()!=m["sha256"]:raise ValueError("archive checksum")
    return p

def normalize(v):
    v=np.asarray(v,dtype=float).ravel()
    if not np.isfinite(v).all() or np.any(v<0) or v.sum()<=0:raise ValueError("invalid profile")
    return v/v.sum()

def profiles(mat,keep):
    x=mat[:,keep]
    if x.shape[1]==0:raise ValueError("empty library")
    depth=np.asarray(x.sum(axis=0)).ravel()
    if np.any(depth<=0):raise ValueError("zero-depth barcode")
    return normalize(x.sum(axis=1)),normalize(x @ (1/depth))

def dist(a,b):
    return dict(js=float(jensenshannon(a,b,base=2)),hellinger=float(np.linalg.norm(np.sqrt(a)-np.sqrt(b))/np.sqrt(2)))

def run(path):
    ref=None;all_profiles={};qc=[];versions=[]
    with tarfile.open(path) as t:
        for name,gsm in SAMPLES.items():
            pref=f"GSM{gsm}_{name}"
            def read(s):return gzip.GzipFile(fileobj=t.extractfile(pref+s))
            with read("features.tsv.gz") as f:
                feat=[line.decode().rstrip("\n").split("\t") for line in f]
            ids=[r[0] for r in feat]
            if len(set(ids))!=len(ids) or any(len(r)!=3 or r[2]!="Gene Expression" for r in feat):raise ValueError("feature table")
            if ref is None:ref=ids
            if ref!=ids:raise ValueError("feature order mismatch")
            with read("barcodes.tsv.gz") as f:barcodes=[l.strip() for l in f]
            if len(barcodes)!=len(set(barcodes)):raise ValueError("duplicate barcodes")
            with read("matrix.mtx.gz") as f:
                f.readline();versions.append(f.readline().decode().strip())
            with read("matrix.mtx.gz") as f: m=mmread(f).tocsc()
            if m.shape!=(len(ids),len(barcodes)) or np.any(m.data<0) or not np.isfinite(m.data).all() or not np.all(m.data==m.data.astype(np.int64)):raise ValueError("invalid count matrix")
            d=np.asarray(m.sum(axis=0)).ravel();g=np.diff(m.indptr)
            keep=d>0;strict=(d>=500)&(g>=200)
            a,b=profiles(m,keep);c,e=profiles(m,strict)
            all_profiles[name]={"summed":a,"equal_barcode":b,"strict_summed":c,"strict_equal_barcode":e}
            qc.append(dict(sample=name,gsm=f"GSM{gsm}",features=len(ids),barcodes=len(barcodes),nonzero=int(sum(keep)),strict_retained=int(sum(strict)),total_umis=int(d.sum())))
    results=[]
    for method in all_profiles["D0"]:
        ref0=all_profiles["D0"][method]
        for day in (14,21,28):
            o=all_profiles[f"D{day}O"][method];r=all_profiles[f"D{day}R"][method]
            for contrast,a,b in [("regrown_vs_original",r,o),("regrown_vs_day0",r,ref0),("original_vs_day0",o,ref0)]:
                results.append(dict(method=method,day=day,contrast=contrast,**dist(a,b)))
        for day in (1,3,7):
            results.append(dict(method=method,day=day,contrast="early_vs_day0",**dist(all_profiles[f"D{day}"][method],ref0)))
    summary=dict(qc=qc,feature_count=len(ref),metadata_versions=sorted(set(versions)),distances=results)
    return summary
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--cache",type=Path,required=True);p.add_argument("--offline",action="store_true");a=p.parse_args()
    z=run(get(a.cache,a.offline));(ROOT/"results"/"summary.json").write_text(json.dumps(z,indent=2)+"\n")
    print(json.dumps(z,indent=2))
