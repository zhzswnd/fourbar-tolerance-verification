"""Independently verify each rejected end of the design brackets using only
integer arithmetic. The phase and dimensions are selected from the trace."""
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
import json
base=Path(__file__).resolve().parents[1]/'results'
S=10**45
def unit(p,t):
    d,a,b,c=p
    x=(1-t*t)/(1+t*t); y=2*t/(1+t*t)
    m=d-a*x;n=-a*y;R=m*m+n*n
    h=(b*b-R-c*c)/(2*c)
    disc=R-h*h
    assert disc>0
    v=isqrt((disc*S*S)//1)
    def pair(u,w):
        z=[(u*h+w*Q(j,S))/R for j in (v,v+1)]
        return min(z),max(z)
    a1,a2=pair(m,-n),pair(n,m)
    assert a2[0]>0
    return a1,a2
def check(p,h,t,tau):
    q=[u+i*v for u,v,i in zip(p,h,(-1,1,1,-1))]
    x,y=unit(p,t),unit(q,t)
    dot=sum(max(i*j for i in a for j in b) for a,b in zip(x,y))
    gap=(1-tau**2)/(1+tau**2)-dot
    assert gap>0
    return gap
rows=list(map(json.loads,(base/'allocation.jsonl').read_text().splitlines()))
for pat in ['coupler','proportional','relative']:
    subset=[r for r in rows if r['pattern']==pat]
    bad=min((r for r in subset if not r['ok']),key=lambda r:Q(r['parameter']))
    good=max((r for r in subset if r['ok']),key=lambda r:Q(r['parameter']))
    assert Q(good['parameter'])<Q(bad['parameter'])
    assert all(r['charts_checked']==56 and r['max_degree']<=6 for r in subset if r['ok'])
    lo,hi=map(Q,bad['witness'][-1][1:])
    t=(lo+hi)/2
    gap=check(list(map(Q,bad['nominal'])),list(map(Q,bad['widths'])),t,Q(bad['tau']))
    print(pat,'pass',good['parameter'],'reject',bad['parameter'],'t',t,'cosine slack times 10^15 exceeds',int(gap*10**15))
