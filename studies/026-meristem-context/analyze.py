"""Fixed-edge crop audit for eight archived WT meristems."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
from urllib.request import urlopen
import numpy as np

ROOT = Path(__file__).resolve().parent
PLANTS = ("P1", "P2", "P5", "P6", "P8", "P9", "P10", "P11")
WIDTHS = (.25, .50, .75)

def decode(geometry, contacts):
    rows = list(csv.reader(geometry))
    if rows[0][:2] != ["Label", "Value"] or rows[0][2] not in ("Area (µm²)", "Area (micro m^2)") or rows[0][3:] != ["Center_X", "Center_Y", "Center_Z"]:
        raise ValueError("geometry header")
    ids, coords = [], []
    for row in rows[1:]:
        if not row or not any(row):
            continue
        if len(row) == 1 and row[0].startswith(("Area HeatMap results for mesh ", "Signal range:")):
            continue
        if len(row) != 6:
            raise ValueError("unexpected geometry row")
        label = int(row[0])
        values = np.asarray(list(map(float, row[1:])))
        if label <= 0 or not np.isfinite(values).all() or values[1] <= 0 or label in ids:
            raise ValueError("invalid geometry")
        ids.append(label)
        coords.append(values[2:])
    lookup = {v:i for i,v in enumerate(ids)}
    directed = {}
    reader = csv.reader(contacts)
    if [x.strip() for x in next(reader)] != ["label", "neighbor", "wall area"]:
        raise ValueError("contact header")
    for row in reader:
        if not row:
            continue
        if len(row) != 3:
            raise ValueError("contact row")
        a,b = map(int,row[:2])
        w = float(row[2])
        if a == b or a not in lookup or b not in lookup or (a,b) in directed or not math.isfinite(w) or w < 0:
            raise ValueError("invalid contact")
        directed[a,b] = w
    if any((b,a) not in directed or (directed[a,b]>0)!=(directed[b,a]>0) for a,b in directed):
        raise ValueError("nonreciprocal contact")
    edges = np.asarray(sorted((lookup[a],lookup[b]) for a,b in directed if a < b and directed[a,b]>0),dtype=int).reshape(-1,2)
    return np.asarray(coords),edges

def degrees(edges, n):
    return np.bincount(edges.ravel(), minlength=n)

def r(edges, degree):
    if len(edges) < 2:
        return float("nan")
    a,b = degree[edges[:,0]],degree[edges[:,1]]
    mean = (a.sum()+b.sum())/(2*len(a))
    x,y = a-mean,b-mean
    variance = x@x+y@y
    return float(2*(x@y)/variance) if variance else float("nan")

def audit(coords, edges, axis, width):
    n=len(coords); c=coords[:,axis]; lo,hi=c.min(),c.max()
    if hi<=lo:
        raise ValueError("constant axis")
    keep=(c>=lo+(hi-lo)*(1-width)/2)&(c<=hi-(hi-lo)*(1-width)/2)
    inside=edges[keep[edges].all(axis=1)]
    crossing=edges[keep[edges].sum(axis=1)==1]
    halo=np.unique(crossing[~keep[crossing]])
    expand=keep.copy();expand[halo]=True
    full=degrees(edges,n);crop=degrees(inside,n);restored=degrees(edges[expand[edges].all(axis=1)],n)
    assert np.array_equal(full[keep],restored[keep])
    a,b,h=(r(inside,d) for d in [full,crop,restored])
    assert a==h or (math.isnan(a) and math.isnan(h))
    # Compare independently against an oriented-edge Pearson implementation.
    if math.isfinite(a):
        x,y=full[inside[:,0]],full[inside[:,1]]
        assert abs(a-np.corrcoef(np.r_[x,y],np.r_[y,x])[0,1])<1e-12
    guard=inside[(full[inside]==crop[inside]).all(axis=1)]
    g1,g2=r(guard,full),r(guard,crop)
    assert g1==g2 or (math.isnan(g1) and math.isnan(g2))
    return dict(total_cells=n,total_edges=len(edges),retained_cells=int(keep.sum()),retained_edges=len(inside),crossing_edges=len(crossing),halo_cells=len(halo),source_r=a,cropped_r=b,halo_r=h,delta=b-a,sign_flip=int(a*b<0),guard_edges=len(guard),guard_source_r=g1,guard_crop_r=g2)

def checked(cache, row, offline):
    path=cache/row["path"]
    if not path.exists():
        if offline:
            raise FileNotFoundError(path)
        path.parent.mkdir(parents=True,exist_ok=True)
        data=urlopen(row["url"],timeout=60).read()
        if hashlib.sha256(data).hexdigest()!=row["sha256"]:
            raise ValueError("checksum mismatch")
        path.write_bytes(data)
    if hashlib.sha256(path.read_bytes()).hexdigest()!=row["sha256"]:
        raise ValueError("checksum mismatch")
    return path

def run(cache, out, offline):
    manifest=json.loads((ROOT/"sources.json").read_text())
    files={m["path"]:m for m in manifest}
    assert len(files)==80
    records=[]
    for plant in PLANTS:
        for t in range(5):
            names=[f"Data/WT/{plant}/{prefix}{plant}T{t}.csv" for prefix in ("area","cellularConnectivityNetwork")]
            with checked(cache,files[names[0]],offline).open(encoding="utf-8-sig") as g,checked(cache,files[names[1]],offline).open(encoding="utf-8-sig") as e:
                coords,edges=decode(g,e)
            for axis in range(2):
                for width in WIDTHS:
                    records.append(dict(plant=plant,frame=t,axis="xy"[axis],width=width,primary=int(t==0 and axis==0 and width==.5),**audit(coords,edges,axis,width)))
    out.mkdir(parents=True,exist_ok=True)
    with (out/"audit.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(records[0]));w.writeheader();w.writerows(records)
    return records

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--cache",type=Path,required=True)
    p.add_argument("--output",type=Path,default=ROOT/"results")
    p.add_argument("--offline",action="store_true")
    args=p.parse_args()
    rows=run(args.cache,args.output,args.offline)
    print("settings",len(rows),"primary",sum(x["primary"] for x in rows))
    print("up",sum(x["delta"]>0 for x in rows),"down",sum(x["delta"]<0 for x in rows),"flips",sum(x["sign_flip"] for x in rows))
