"""Bisection on three nested families. Fractions are exact throughout."""
from sextic import Box,Q,direct6
from pathlib import Path
from dataclasses import asdict
import json
out=Path(__file__).resolve().parents[1]/'results'
A=tuple(map(Q,['254','108','279.4','270.5']))
H=tuple(map(Q,['.5','.3','.5','.5']))
T=tuple(map(Q,['53.7420','9.4407','60','16.325']))
def data(tag,x):
    if tag=='coupler':return A,(H[0],H[1],x,H[3]),Q(1,300)
    if tag=='proportional':return A,tuple(h*x for h in H),Q(1,300)
    if tag=='relative':return T,tuple(p*x for p in T),Q(1,40)
    raise ValueError(tag)
def check(tag,x,f):
    p,h,t=data(tag,x)
    r=direct6(Box.from_lists(p,h),t)
    print(json.dumps(dict(pattern=tag,parameter=str(x),nominal=p,widths=h,total=sum(h),tau=t,**asdict(r)),default=str),file=f,flush=True)
    return r.ok
def trace(tag,lo,hi,n,f):
    assert check(tag,lo,f) and not check(tag,hi,f)
    for k in range(n):
        mid=(lo+hi)/2
        if check(tag,mid,f):lo=mid
        else:hi=mid
    print(tag,str(lo),str(hi),float(lo),float(hi),float(sum(data(tag,lo)[1])),float(sum(data(tag,hi)[1])),flush=True)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    with (out/'allocation.jsonl').open('w') as f:
        trace('coupler',Q('0.0001'),Q('.1'),14,f)
        trace('proportional',Q('0.1'),Q(7,9),16,f)
        trace('relative',Q('.0012'),Q('.00128'),12,f)

