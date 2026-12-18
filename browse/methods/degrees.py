"""Validated degree-input wrapper. No floating-point transcendental data.
Uses only brackets. A failure to decide at the final precision is UNKNOWN.
"""
from fractions import Fraction as F
import json,sys
from pathlib import Path
from endpoint import decide,rat

def atan_bounds(q,b):
    x=F(1,q);current=x;s=F();n=0
    while True:
        s+=current/(2*n+1);current*=-x*x;n+=1
        u=s+current/(2*n+1)
        if abs(s-u)<F(1,1<<b):return min(s,u),max(s,u)

def series_bounds(x,start,b):
    # sin or cos for 0 <= x <= 2. The first omitted term at index >= 3
    # begins an alternating sequence with decreasing absolute terms.
    v=x**start;s=F();n=start
    while True:
        s+=v
        v*=-(x*x)/((n+1)*(n+2));n+=2
        if n>=3 and abs(v)<F(1,1<<b):return min(s,s+v),max(s,s+v)

def tangent_bounds(deg,b):
    # pi = 16 atan(1/5) - 4 atan(1/239), then round outwards.
    d=rat(deg)
    if not 0<d<180:raise ValueError('allowance must lie in (0,180) degrees')
    if d==90:return F(1),F(1)
    B=1<<(b+24)
    a,c=atan_bounds(5,b+32);e,f=atan_bounds(239,b+32)
    lo=F((d*B*(16*a-4*f))//360,B)
    hi=F(-((-d*B*(16*c-4*e))//360),B)
    if not 0<=lo<=hi<=2:raise ArithmeticError
    # Lipschitz continuity of sine and cosine with constant 1 bounds variation from lo.
    s1,s2=series_bounds(lo,1,b+24);c1,c2=series_bounds(lo,0,b+24)
    if c1<=hi-lo:return None
    G=1<<b
    return (F(((s1-(hi-lo))*G)//(c2+(hi-lo)),G),F(-((-(s2+(hi-lo))*G)//(c1-(hi-lo))),G))

def degrees(case,steps=(40,80,160)):
    trace=[]
    for b in steps:
        a,c=[tangent_bounds(case[k],b) for k in ('plus_deg','minus_deg')]
        if a is None or c is None or min(a[0],c[0])<=0:continue
        for j,status in enumerate(('PASS','REJECT')):
            q=dict(box=case['box'],phase=case.get('phase'),plus=a[j],minus=c[j])
            result=decide(q)
            trace.append(dict(bits=b,side='inner' if not j else 'outer',plus=a[j],minus=c[j],result=result))
            if result['status'] in [status,'INVALID']:
                return dict(status=result['status'],trace=trace)
    return dict(status='UNKNOWN',trace=trace)
if __name__=='__main__':
    print(json.dumps(degrees(json.loads(Path(sys.argv[1]).read_text())),default=str,indent=2))
