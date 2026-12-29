"""Exact enumeration of abstract state-count histories; no biological parameters."""
import itertools,json
from pathlib import Path
ROOT=Path(__file__).resolve().parent

def compositions(n,k):
    if k==1:
        yield (n,)
    else:
        for i in range(n+1):
            for tail in compositions(n-i,k-1):
                yield (i,)+tail

def margins(flat):
    return tuple(sum(flat[i*3:(i+1)*3]) for i in range(3)),tuple(sum(flat[i::3]) for i in range(3))

def switches(flat):
    return sum(flat)-flat[0]-flat[4]-flat[8]

def flows(a,b):
    if len(a)!=3 or len(b)!=3 or min(*a,*b)<0 or sum(a)!=sum(b):raise ValueError("incompatible margins")
    for r0 in compositions(a[0],3):
        if any(x>y for x,y in zip(r0,b)):continue
        rem=tuple(y-x for x,y in zip(r0,b))
        for r1 in compositions(a[1],3):
            if any(x>y for x,y in zip(r1,rem)):continue
            r2=tuple(y-x for x,y in zip(r1,rem))
            if sum(r2)==a[2]:yield r0+r1+r2

def bounds(a,b):
    n=sum(a)
    if sum(b)!=n or len(a)!=3 or len(b)!=3 or min(*a,*b)<0:raise ValueError("incompatible margins")
    return sum(abs(x-y) for x,y in zip(a,b))//2,n-sum(max(0,x+y-n) for x,y in zip(a,b))

def audit(a,b):
    fs=list(flows(a,b))
    assert all(margins(f)==(a,b) for f in fs)
    lo=min(fs,key=switches);hi=max(fs,key=switches)
    assert (switches(lo),switches(hi))==bounds(a,b)
    return dict(initial=a,terminal=b,feasible_tables=len(fs),min_switches=switches(lo),max_switches=switches(hi),min_example=lo,max_example=hi,min_A_to_C=min(f[2] for f in fs),max_A_to_C=max(f[2] for f in fs))

def exhaustive(n=8):
    records={}
    for f in compositions(n,9):
        a,b=margins(f);v=switches(f);k=(a,b)
        if k not in records:records[k]=[v,v]
        else:records[k]=[min(records[k][0],v),max(records[k][1],v)]
    for (a,b),v in records.items():assert tuple(v)==bounds(a,b)
    assert len(records)==len(list(compositions(n,3)))**2
    return dict(total_entities=n,margin_pairs=len(records),all_integer_tables=sum(1 for _ in compositions(n,9)),pairs_nonidentifiable=sum(lo<hi for lo,hi in records.values()))

def main():
    times=[(12,6,2),(8,8,4),(6,8,6)]
    steps=[audit(a,b) for a,b in zip(times,times[1:])]
    d=dict(abstract_only=True,snapshots=times,steps=steps,feasible_two_step_table_sequences=steps[0]["feasible_tables"]*steps[1]["feasible_tables"],exhaustive=exhaustive())
    (ROOT/"results"/"summary.json").write_text(json.dumps(d,indent=2)+"\n");print(json.dumps(d,indent=2))
if __name__=="__main__":main()
