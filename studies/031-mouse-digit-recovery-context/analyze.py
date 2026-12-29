"""Whole-library descriptive distance from unamputated digit tip."""
import argparse, gzip, hashlib, json, tarfile
from pathlib import Path
from urllib.request import urlopen
import numpy as np
from scipy.io import mmread
from scipy.spatial.distance import jensenshannon
ROOT=Path(__file__).resolve().parent

def get(cache,offline):
    manifest=json.loads((ROOT/'sources.json').read_text())
    cache.mkdir(parents=True,exist_ok=True)
    for item in manifest['files']:
        p=cache/item['file']
        if not p.exists():
            if offline: raise FileNotFoundError(p)
            with urlopen(item['url'],timeout=120) as src,p.open('wb') as dst:
                while b:=src.read(1024*1024): dst.write(b)
        with p.open('rb') as f:
            if hashlib.file_digest(f,'sha256').hexdigest()!=item['sha256']: raise ValueError('archive checksum: '+str(p))
    return manifest

def normalize(v):
    v=np.asarray(v,dtype=float).ravel()
    if not np.isfinite(v).all() or np.any(v<0) or v.sum()<=0: raise ValueError('invalid profile')
    return v/v.sum()

def profiles(mat,keep):
    x=mat[:,keep]
    depth=np.asarray(x.sum(axis=0)).ravel()
    if x.shape[1]==0 or np.any(depth<=0): raise ValueError('empty library or zero-depth barcode')
    return normalize(x.sum(axis=1)),normalize(x @ (1/depth))

def dist(a,b):
    return dict(js=float(jensenshannon(a,b,base=2)),hellinger=float(np.linalg.norm(np.sqrt(a)-np.sqrt(b))/np.sqrt(2)))

def feature_ids(f):
    rows=[l.decode().rstrip('\r\n').split('\t') for l in f]
    if any(len(r) not in (2,3) or (len(r)==3 and r[2]!='Gene Expression') for r in rows): raise ValueError('unsupported features')
    ids=[r[0] for r in rows]
    if len(ids)!=len(set(ids)): raise ValueError('duplicate IDs')
    return ids

def align(ids,vector,common):
    idx={v:i for i,v in enumerate(ids)}
    return normalize(vector[[idx[x] for x in common]])

def run(cache,manifest):
    samples={};qc=[]
    with tarfile.open(cache/'GSE143888_RAW.tar') as archive:
        for s in manifest['samples']:
            name=s['day']; prefix=s['prefix']
            def read(kind):
                path=prefix+kind+'.gz'
                return gzip.GzipFile(fileobj=archive.extractfile(path)) if name!=28 else gzip.open(cache/path)
            with read(s['features']) as f: ids=feature_ids(f)
            with read('barcodes.tsv') as f: bc=[l.strip() for l in f]
            if len(bc)!=len(set(bc)): raise ValueError('duplicate barcodes')
            with read('matrix.mtx') as f: m=mmread(f).tocsc()
            m.sum_duplicates(); m.eliminate_zeros()
            if m.shape!=(len(ids),len(bc)) or np.any(m.data<0) or not np.isfinite(m.data).all() or not np.all(m.data==m.data.astype(np.int64)): raise ValueError('invalid count matrix')
            d=np.asarray(m.sum(axis=0)).ravel(); g=np.diff(m.indptr); keep=d>0; strict=(d>=500)&(g>=200)
            a,b=profiles(m,keep); c,e=profiles(m,strict)
            samples[name]=(ids,{'summed':a,'equal_barcode':b,'strict_summed':c,'strict_equal_barcode':e})
            qc.append(dict(day=name,gsm=s['gsm'],features=len(ids),barcodes=len(bc),nonzero=int(sum(keep)),strict_retained=int(sum(strict)),total_umis=int(d.sum())))
    common=sorted(set.intersection(*(set(v[0]) for v in samples.values())))
    all_profiles={day:{method:align(ids,v,common) for method,v in pr.items()} for day,(ids,pr) in samples.items()}
    results=[]
    for method in all_profiles[0]:
        ref=all_profiles[0][method]
        for day in sorted(all_profiles):
            results.append(dict(day=day,method=method,**dist(all_profiles[day][method],ref)))
    return dict(common_features=len(common),qc=qc,distances=results)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--cache',type=Path,required=True);p.add_argument('--offline',action='store_true');a=p.parse_args()
    z=run(a.cache,get(a.cache,a.offline));(ROOT/'results'/'summary.json').write_text(json.dumps(z,indent=2)+'\n')
    print(json.dumps(z,indent=2))
