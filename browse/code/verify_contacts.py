"""Separate Fraction-interval reconstruction of each certified vertex equality.
No solver import. Relies only on Python's standard library. Splits free lengths if needed."""
import json
from pathlib import Path
from fractions import Fraction as F
from itertools import product
from math import isqrt
root=Path(__file__).resolve().parents[1]
class Range:
    def __init__(self,x,y=None):
        self.l,self.h=F(x),F(y) if y!=None else F(x)
        assert self.l<=self.h
    def __add__(p,q):return Range(p.l+q.l,p.h+q.h)
    def __neg__(p):return Range(-p.h,-p.l)
    def __sub__(p,q):return p+(-q)
    def __mul__(p,q):
        x=[a*b for a in [p.l,p.h] for b in [q.l,q.h]]
        return Range(min(x),max(x))
    def __truediv__(p,q):
        assert q.l>0
        return p*Range(1/q.h,1/q.l)
    def sqrt(p):
        if p.h<0:return None
        n=10**36
        return Range(F(isqrt(max(0,p.l*n*n//1)),n),F(1+isqrt(p.h*n*n//1),n))
one,two=Range(1),Range(2)
def solve(x,y,r,n):
    z=(n-r*r).sqrt()
    if z is not None:
        for t in [z,-z]:yield (x*r-y*t)/n,(y*r+x*t)/n
def generate(k,d,a,b,c):
    if k==0:
        n=b*b+d*d
        for m,w in solve(d,-b,(a*a-n-c*c)/(two*c),n):
            yield (d+c*m)/a,(c*w-b)/a,m,w,Range(0),b
    if k==1:
        n=a*a+b*b
        for s in [b,-b]:
            for x,y in solve(a,-s,(d*d+n-c*c)/(two*d),n):
                yield x,y,(a*x-s*y-d)/c,(a*y+s*x)/c,-s*y,s*x
    if k==3:
        n=c*c+b*b
        for x,y in solve(one,Range(0),(d*d+a*a-n)/(two*d*a),one):
            X=d-a*x;Y=-a*y
            for p,q in solve(X,Y,-c,n):
                if (X*q-Y*p).h>0:yield x,y,p,q,b*q,-b*p
def check(r,midpoint=None):
    P,H=[list(map(F,r[i])) for i in ('P','H')]
    mid=P if midpoint is None else list(map(F,midpoint))
    ends=[(i-h,i+h) for i,h in zip(mid,H)]
    assert len(ends)==4 and all(l<=p<=u for p,(l,u) in zip(P,ends))
    V=list(map(F,r['vertex']))
    assert len(P)==len(H)==len(V)==4 and all(h>0 for h in H)
    for d,a,b,c in product(*ends):assert min(d,a,b,c)>0 and abs(b-c)<d-a and d+a<b+c
    assert all(x in e for x,e in zip(V,ends))
    D,A,B,C=map(Range,P)
    j,t,g=r['chart'],F(r['t']),F(r['tau']);assert abs(j)==1 and g>0
    co,si=Range((1-g*g)/(1+g*g)),Range(2*g/(1+g*g))
    def unit(q):
        d,a,b,c=q
        X=d-a*j*(1-t*t)/(1+t*t);Y=-a*j*2*t/(1+t*t);n=X*X+Y*Y
        pts=list(solve(Range(X),Range(Y),Range((b*b-n-c*c)/(2*c)),Range(n)))
        return next((m,w) for m,w in pts if w.l>0)
    m,w=unit(P);x,y=unit(V)
    assert (x*m+y*w).h<co.l
    def clear(k,q,l,h,depth):
        q[k]=Range(l,h)
        d,a,b,c=q
        for x,y,p,u,L,R in generate(k,d,a,b,c):
            if u.h<=0:continue
            # Nominal trial vector is the actual coupler plus v.
            dx=D-d;dy=a-A;dz=C-c
            sx=C*((co-one)*p-si*u);sy=C*((co-one)*u+si*p)
            vx=dx+dy*x+dz*p+sx;vy=dy*y+dz*u+sy
            projs=[dx*L,dy*(x*L+y*R),dz*(p*L+u*R)]
            projs.pop([0,1,3].index(k))
            test=b*b-B*B+two*(projs[0]+projs[1]+sx*L+sy*R)+vx*vx+vy*vy
            if test.h>0:
                if depth==0:return False
                mid=(l+h)/2
                return clear(k,q,l,mid,depth-1) and clear(k,q,mid,h,depth-1)
        return True
    for k in [0,1,3]:
        axes=list(ends);axes[2]=[ends[2][1]];axes[k]=[0]
        for vals in product(*axes):assert clear(k,list(map(Range,vals)),*ends[k],10),(r['id'],k,vals)
if __name__=='__main__':
    if not __debug__:raise ValueError('assertions required')
    cases=json.loads((root/'results/contact.json').read_text())
    done=set()
    for r in cases:
        if not r['certified']:continue
        ident=json.dumps({k:v for k,v in r.items() if k!='id'})
        if ident in done:continue
        check(r);done.add(ident)
        print(r['id'],'verified')
    print(len(done),'distinct certificates checked')



