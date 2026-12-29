"""Audit deposited wing-disc contact matrices without modeling signaling."""
import argparse
import csv
from decimal import Decimal
import hashlib
import importlib.util
import json
from pathlib import Path
from urllib.request import urlretrieve

import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parent
BASE="https://raw.githubusercontent.com/fberkemeier/MultiLayer-NotchDelta/3b57131a149ff4723dbdf43e401c0ee2cbb141af/data"
SAMPLES=("wd_1","wd_2","wd_3","wd_1_mbs","wd_2_mbs","wd_3_mbs")
DEPTHS=(0,5,10,20)
INPUTS=json.loads((ROOT/"inputs.json").read_text())
# Reuse the tested Study 023 same-edge estimand unchanged. A sibling repository
# study is required; no biological model or source analysis code is executed.
def load_audit():
    path=ROOT.parent/"023-annotated-embryo-context/analyze.py"
    spec=importlib.util.spec_from_file_location("audit023",path)
    module=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module.audit

def checked(cache,name,offline):
    p=cache/name
    if not p.exists():
        if offline: raise FileNotFoundError(p)
        cache.mkdir(parents=True,exist_ok=True)
        folder="adjacency_matrices/" if name.startswith("adjacency") else "cell_geometry/" if name.startswith("cell_geometry") else ""
        urlretrieve(f"{BASE}/{folder}{name}",p)
    if hashlib.sha256(p.read_bytes()).hexdigest()!=INPUTS[name]:
        raise ValueError(f"checksum mismatch: {name}")
    return p

def choose_layer(depth,gap,n):
    d=Decimal(str(depth)); g=Decimal(str(gap))
    return min(range(n),key=lambda k:(abs(k*g-d),k))

def decode(matrix,geometry):
    a=np.asarray(matrix,float)
    g=geometry.sort_values("label")
    n=len(g)
    if a.shape!=(n,n) or not np.array_equal(g.label.to_numpy(),np.arange(n)):
        raise ValueError("shape or label mismatch")
    if not np.isfinite(a).all() or np.any(a<0) or np.any(np.diag(a)!=0):
        raise ValueError("invalid adjacency weights")
    support=a>0
    if not np.array_equal(support,support.T):
        raise ValueError("asymmetric positive contact support")
    area=g.area.to_numpy(float); xy=g[["centroid_x","centroid_y"]].to_numpy(float)
    if np.any(~np.isfinite(area)) or np.any(area<0):
        raise ValueError("invalid area")
    present=(area>0)&np.isfinite(xy).all(axis=1)
    if np.any((area>0)&~np.isfinite(xy).all(axis=1)) or np.any(support&~np.outer(present,present)):
        raise ValueError("positive contact has invalid endpoint")
    compact=support[np.ix_(present,present)]
    edges=np.column_stack(np.where(np.triu(compact,1)))
    return np.column_stack((xy[present],np.zeros(present.sum()))),edges

def run(cache,output,offline=False):
    audit=load_audit()
    meta=pd.read_csv(checked(cache,"wing_region_metadata.csv",offline)).set_index("wing_region")
    rows=[]
    for s in SAMPLES:
        metadata=meta.loc[s]
        geom=pd.read_csv(checked(cache,f"cell_geometry_{s}.csv",offline))
        n=int(metadata.n_layers)
        gap=float(metadata.gap)
        with pd.ExcelFile(checked(cache,f"adjacency_matrices_{s}.xlsx",offline)) as book:
            expected = [str(i) if s.endswith("_mbs") else f"frame_{i}" for i in range(n)]
            if book.sheet_names!=expected:
                raise ValueError("unexpected sheet sequence")
            for depth in DEPTHS:
                k=choose_layer(depth,gap,n)
                a=pd.read_excel(book,sheet_name=k,header=None).to_numpy()
                xyz,edges=decode(a,geom.loc[geom.frame==k])
                for axis in range(2):
                    for width in (.25,.5,.75):
                        result=audit(xyz,edges,axis,width)
                        rows.append(dict(sample=s,group="Mbs-RNAi" if s.endswith("_mbs") else "canonical",
                            nominal_depth_um=depth,selected_layer=k,actual_depth_um=round(k*gap,5),
                            axis="xy"[axis],width=width,
                            primary=int(not s.endswith("_mbs") and depth==0 and axis==0 and width==.5),
                            **result))
    output.mkdir(parents=True,exist_ok=True)
    with (output/"audit.csv").open("w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    return rows

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--cache",type=Path,default=ROOT/"cache")
    p.add_argument("--output",type=Path,default=ROOT/"results")
    p.add_argument("--offline",action="store_true")
    a=p.parse_args()
    rows=run(a.cache,a.output,a.offline)
    for r in rows:
        if r["nominal_depth_um"]==0 and r["axis"]=="x" and r["width"]==.5:
            print(r)
