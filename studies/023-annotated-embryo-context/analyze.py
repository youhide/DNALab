"""Reproduce a fixed-edge boundary-context audit of the deposited embryo mesh."""
import argparse
import csv
from hashlib import sha256
from pathlib import Path
from urllib.request import urlretrieve

import h5py
import numpy as np

ROOT = Path(__file__).resolve().parent
COMMIT = "0f8f55f4e99e2ba97a1b28a714c1f61147f5da4d"
BASE = f"https://raw.githubusercontent.com/f-brauns/GastrulationTensionIsogonal/{COMMIT}/Data/Snail/Snapshot%20Meshes"
FILES = {
    "cellCentroids.h5": "b382d48fafadf0522ec01cb1db4204ca013d764b3c354ee76143dc1c2e5891a5",
    "cellNeighbors.h5": "01deafd721fd1d83563a4ad4ac4618ad0436c47a33461b65ca4f4a8737ed42cb",
}


def verified_file(cache, name, offline):
    path = cache / name
    if not path.exists():
        if offline:
            raise FileNotFoundError(path)
        cache.mkdir(parents=True, exist_ok=True)
        urlretrieve(f"{BASE}/{name}", path)
    with path.open("rb") as stream:
        import hashlib
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    if digest != FILES[name]:
        raise ValueError(f"checksum mismatch: {name}")
    return path


def decode(centroids, rows):
    centroids = np.asarray(centroids)
    rows = np.asarray(rows)
    if centroids.ndim != 2 or centroids.shape[1] != 4 or rows.ndim != 2 or rows.shape[1] < 2:
        raise ValueError("invalid shape")
    ids = centroids[:, 0].astype(np.int64)
    if (not np.isfinite(centroids).all() or np.any(ids != centroids[:, 0]) or
            np.any(ids <= 0) or len(set(ids)) != len(ids) or
            set(ids) != set(rows[:, 0]) or len(rows) != len(ids) or rows.dtype.kind not in "iu"):
        raise ValueError("invalid or mismatched cell IDs")
    lookup = {int(k): i for i, k in enumerate(ids)}
    directed = set()
    for row in rows:
        a = int(row[0])
        for b in row[1:]:
            b = int(b)
            if b == 0:
                continue
            e = (a, b)
            if a == b or b not in lookup or e in directed:
                raise ValueError("invalid, duplicate, or self edge")
            directed.add(e)
    if any((b, a) not in directed for a, b in directed):
        raise ValueError("nonreciprocal adjacency")
    edges = np.asarray(sorted((lookup[a], lookup[b]) for a, b in directed if a < b), dtype=np.int64).reshape(-1, 2)
    return centroids[:, 1:], edges


def degrees(edges, size):
    return np.bincount(edges.ravel(), minlength=size)


def correlation(edges, degree):
    if len(edges) < 2:
        return float("nan")
    a, b = degree[edges[:, 0]], degree[edges[:, 1]]
    x, y = np.r_[a, b].astype(float), np.r_[b, a].astype(float)
    if np.std(x) == 0 or np.std(y) == 0:
        return float("nan")
    return float(np.corrcoef(x, y)[0, 1])


def audit(xyz, edges, axis, width):
    n = len(xyz)
    coordinates = xyz[:, axis]
    lo, hi = coordinates.min(), coordinates.max()
    if not hi > lo:
        raise ValueError("constant axis")
    lower, upper = lo + (hi-lo)*(1-width)/2, hi - (hi-lo)*(1-width)/2
    keep = (coordinates >= lower) & (coordinates <= upper)
    inside = edges[keep[edges].all(axis=1)]
    d_source, d_inside = degrees(edges, n), degrees(inside, n)
    crossing = edges[keep[edges].sum(axis=1) == 1]
    halo = np.unique(crossing[~keep[crossing]])
    expanded = keep.copy()
    expanded[halo] = True
    d_halo = degrees(edges[expanded[edges].all(axis=1)], n)
    if not np.array_equal(d_source[keep], d_halo[keep]):
        raise AssertionError("one-hop halo did not restore source degree")
    guard = inside[(d_source[inside] == d_inside[inside]).all(axis=1)]
    r_source, r_inside, r_halo = (correlation(inside, d) for d in (d_source, d_inside, d_halo))
    guard_source, guard_crop = correlation(guard, d_source), correlation(guard, d_inside)
    return dict(total_cells=n, total_edges=len(edges), retained_cells=int(keep.sum()),
                retained_edges=len(inside), halo_cells=len(halo), crossing_edges=len(crossing),
                source_r=r_source, cropped_r=r_inside, halo_r=r_halo, delta=r_inside-r_source,
                sign_flip=int(r_source*r_inside < 0), guard_edges=len(guard),
                guard_source_r=guard_source, guard_crop_r=guard_crop)


def run(cache, out, offline=False):
    cfile = verified_file(cache, "cellCentroids.h5", offline)
    nfile = verified_file(cache, "cellNeighbors.h5", offline)
    records = []
    with h5py.File(cfile, "r") as c, h5py.File(nfile, "r") as a:
        expected = [f"TP{i:02d}" for i in range(1,61)]
        if sorted(c) != expected or sorted(a) != expected:
            raise ValueError("unexpected timepoints")
        for t in expected:
            xyz, edges = decode(c[t][:], a[t][:])
            for axis in range(3):
                for width in (0.25, 0.50, 0.75):
                    records.append(dict(frame=t, axis="xyz"[axis], width=width,
                        primary=int(t=="TP01" and axis==0 and width==0.50),
                        **audit(xyz, edges, axis, width)))
    out.mkdir(parents=True, exist_ok=True)
    with (out/"audit.csv").open("w", newline="") as stream:
        writer=csv.DictWriter(stream, fieldnames=list(records[0]))
        writer.writeheader()
        writer.writerows(records)
    return records


if __name__ == "__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--cache", type=Path, default=ROOT/"cache")
    p.add_argument("--output", type=Path, default=ROOT/"results")
    p.add_argument("--offline", action="store_true")
    args=p.parse_args()
    rows=run(args.cache,args.output,args.offline)
    q=[r for r in rows if r["primary"]][0]
    print(q)
    print("sensitivity rows",len(rows),"upward",sum(r["delta"]>0 for r in rows),"negative-to-positive",sum(r["source_r"]<0<r["cropped_r"] for r in rows),"other sign flip",sum(r["cropped_r"]<0<r["source_r"] for r in rows))
