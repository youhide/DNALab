"""Aggregate evidence audit and exact toy order-of-events counterexample."""
import csv, itertools, json, hashlib
from fractions import Fraction as F
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parent

def bh(p):
    p=np.asarray(p,dtype=float)
    if not len(p) or not np.isfinite(p).all() or np.any((p<0)|(p>1)):raise ValueError("invalid p")
    ix=np.argsort(p,kind="stable");q=np.empty_like(p)
    q[ix]=np.minimum(1,np.minimum.accumulate((p[ix]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1])
    return q

def evidence():
    source=json.loads((ROOT/"sources.json").read_text())["published_figure"]
    if hashlib.sha256((ROOT/"published_figure3j.csv").read_bytes()).hexdigest()!=source["transcription_sha256"]:
        raise ValueError("transcription checksum mismatch")
    with (ROOT/"published_figure3j.csv").open() as stream:
        rows=list(csv.DictReader(stream))
    assert sum(int(x["hollow_cells"])+int(x["ridge_cells"] or 0) for x in rows)==254
    tests=[x for x in rows if x["reported_p"]]
    p=[float(x["reported_p"]) for x in tests]
    q=bh(p)
    return [dict(layer=x["layer"],hollow_cells=int(x["hollow_cells"]),ridge_cells=int(x["ridge_cells"]),reported_p=v,bh_adjusted=float(a),bonferroni=min(1,v*len(p))) for x,v,a in zip(tests,p,q)]

def split(cell,axis):
    x0,y0,x1,y1=cell
    if axis=="x":
        m=(x0+x1)/2;return ((x0,y0,m,y1),(m,y0,x1,y1))
    if axis=="y":
        m=(y0+y1)/2;return ((x0,y0,x1,m),(x0,m,x1,y1))
    raise ValueError("axis")

def scale(cell,axis):
    x0,y0,x1,y1=cell
    if axis=="x":return (2*x0,y0,2*x1,y1)
    if axis=="y":return (x0,2*y0,x1,2*y1)
    raise ValueError("axis")

def longest(cell):
    w=cell[2]-cell[0];h=cell[3]-cell[1]
    if w==h:raise ValueError("ambiguous division axis")
    return "x" if w>h else "y"

def area(cell):
    return (cell[2]-cell[0])*(cell[3]-cell[1])

def cycle(cells,axis):
    a_mid=tuple(d for c in cells for d in split(c,axis))
    b_mid=tuple(scale(c,axis) for c in cells)
    a_end=tuple(scale(c,axis) for c in a_mid)
    b_end=tuple(d for c in b_mid for d in split(c,longest(c)))
    assert a_end==b_end
    assert len(a_mid)==2*len(b_mid)
    assert sum(map(area,a_mid))==sum(map(area,cells))
    assert sum(map(area,b_mid))==2*sum(map(area,cells))
    assert all(area(x)==area(cells[0]) for x in a_end)
    return a_mid,b_mid,a_end

def simulate():
    checks=0;cases=0
    for ratio in (F(3,4),F(1),F(5,4)):
        for seq in itertools.product("xy",repeat=8):
            cells=((F(0),F(0),ratio,F(1)),)
            for axis in seq:
                _,_,cells=cycle(cells,axis);checks+=1
            assert len(cells)==256
            cases+=1
    return dict(synthetic_cases=cases,exact_cycle_endpoints=checks,final_cells_per_case=256,intermediate_count_ratio_division_to_growth=2,intermediate_mean_area_ratio_growth_to_division=4)

if __name__=="__main__":
    results=dict(published_comparisons=evidence(),synthetic=simulate())
    (ROOT/"results"/"summary.json").write_text(json.dumps(results,indent=2)+"\n")
    print(json.dumps(results,indent=2))
