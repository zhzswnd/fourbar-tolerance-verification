"""Sufficient whole-cycle vertex equality via stationary contacts.
Integer interval arithmetic; floating point proposes only a vertex and a test angle."""
from fractions import Fraction as Q
from math import isqrt,cos,sin,atan2,acos,tan,pi
from itertools import product
from pathlib import Path
import json
ROOT=Path(__file__).resolve().parents[1]
S=1<<112
class I:
    def __init__(self,l,r=None):
        if r is None:r=l
        self.l=int((l*S)//1); self.r=int(-((-r*S)//1));assert self.l<=self.r
    @classmethod
    def raw(cls,l,r):
        v=object.__new__(cls);v.l=l;v.r=r;assert l<=r;return v
    def __neg__(a):return I.raw(-a.r,-a.l)
    def __add__(a,b):return I.raw(a.l+b.l,a.r+b.r)
    def __sub__(a,b):return a+(-b)
    def __mul__(a,b):
        p=(a.l*b.l,a.l*b.r,a.r*b.l,a.r*b.r)
        return I.raw(min(p)//S,-((-max(p))//S))
    def __truediv__(a,b):
        if b.l<=0:raise ArithmeticError('nonpositive denominator enclosure')
        return a*I.raw(S*S//b.r,-((-S*S)//b.l))
    def sqrt(a):
        if a.r<0:return None
        return I.raw(isqrt(max(a.l,0)*S),isqrt(a.r*S)+1)
def dot(x,y):return x[0]*y[0]+x[1]*y[1]
def rot(x):return (-x[1],x[0])
def mul(r,x):return (r*x[0],r*x[1])
def add(x,y):return (x[0]+y[0],x[1]+y[1])
def lin(v,k,n):
    # all unit vectors p satisfying v.p=k, given n=v.v>0
    root=(n-k*k).sqrt()
    if root is not None:
        for r in [root,-root]:yield add(mul(k/n,v),mul(r/n,rot(v)))
def states(i,d,a,b,c):
    if i==0:
        v=(d,-b);n=d*d+b*b
        for u in lin(v,(n+a*a-c*c)/(two*a),n):
            yield u,mul(one/c,add(mul(a,u),(-d,b)))
    if i==1:
        n=a*a+b*b
        ex=(n-d*d-c*c)/(two*d*c)
        ey=(one-ex*ex).sqrt()
        if ey is not None:
            e=ex,ey;v=add((d,zero),mul(c,e))
            for u in lin(v,a,n):yield u,e
    if i==3:
        n=b*b+c*c
        ux=(d*d+a*a-n)/(two*d*a)
        uy=(one-ux*ux).sqrt()
        if uy is not None:
            for y in (uy,-uy):
                u=ux,y;z=add((d,zero),mul(-a,u))
                yield u,add(mul(-c/n,z),mul(b/n,rot(z)))
zero,one,two=map(I,(0,1,2))
def proposal(P,H):
    def angle(q,x,y):
        d,a,b,c=q
        m=d-a*x;n=-a*y;r=m*m+n*n
        return atan2(n,m)+acos(max(-1,min(1,(b*b-r-c*c)/(2*c*r**.5))))
    best=-1
    for j in (1,-1):
        for m in range(-64,65):
            t=Q(m,64)
            x,y=[float(z) for z in (j*(1-t*t)/(1+t*t),j*2*t/(1+t*t))]
            p=angle(list(map(float,P)),x,y)
            for signs in product((-1,1),repeat=4):
                q=[z+k*h for z,k,h in zip(P,signs,H)]
                err=abs(angle(list(map(float,q)),x,y)-p)
                if err>best:
                    best=err;arg=j,t,q
    return arg,Q(int(tan(best/2)*10**13)-1,10**13)
def unit(q,u):
    d,a,b,c=map(I,q)
    z=add((d,zero),mul(-a,u));n=dot(z,z)
    k=(b*b-n-c*c)/(two*c)
    disc=(n-k*k).sqrt()
    if disc is None:raise ArithmeticError
    e=add(mul(k/n,z),mul(disc/n,rot(z)))
    assert e[1].l>0
    return e
def prove(P,H,depth=6):
    P,H=[tuple(map(Q,q)) for q in (P,H)]
    ends=[(x-h,x+h) for x,h in zip(P,H)]
    assert min(x for x,y in ends)>0
    for d,a,b,c in product(*ends):assert d-a>abs(b-c) and d+a<b+c
    (j,t,v),tau=proposal(P,H)
    if tau<=0:return dict(certified=False,reason='proposal too small')
    u=I(j*(1-t*t)/(1+t*t)),I(j*twoq*t/(1+t*t))
    co,si=I((1-tau*tau)/(1+tau*tau)),I(2*tau/(1+tau*tau))
    if dot(unit(P,u),unit(v,u)).r>=co.l:return dict(certified=False,reason='no certified vertex')
    D,A,B,C=map(I,P)
    count=0
    def clean(i,q,l,h,n):
        nonlocal count
        count+=1
        q[i]=I(l,h)
        d,a,b,c=q
        for u,e in states(i,d,a,b,c):
            if e[1].r<=0:continue
            w=add(add((d,zero),mul(-a,u)),mul(c,e))
            vec=[(D-d,zero),mul(a-A,u),mul(C-c,e)]
            dv=add(add(*vec[:2]),vec[2])
            vec[{0:0,1:1,3:2}[i]]=(zero,zero)
            rem=add(add(*vec[:2]),vec[2])
            base=b*b-B*B+two*dot(w,rem)+dot(dv,dv)
            z=add((D,zero),mul(-A,u))
            turn=add(mul(co-one,e),mul(si,rot(e)))
            bound=base+two*C*dot(z,turn)
            if bound.r>0:
                if n==0:return False
                mid=(l+h)/2
                return clean(i,q,l,mid,n-1) and clean(i,q,mid,h,n-1)
        return True
    checks={}
    for i in (0,1,3):
        axis=list(ends);axis[2]=[ends[2][1]];axis[i]=[0]
        checks['dac'[int(i==1)+2*int(i==3)]]=sum(clean(i,list(map(I,q)),*ends[i],depth) for q in product(*axis))
    return dict(certified=all(x==4 for x in checks.values()),chart=j,t=str(t),vertex=list(map(str,v)),tau=str(tau),edges=checks,segments=count)
twoq=2
if __name__=='__main__':
    if not __debug__:raise ValueError('enable assertions')
    from allocation import A,H,T
    cases=json.loads((ROOT/'code/benchmark_cases.json').read_text())
    cases+=[dict(id='Ak'+str(x),P=A,H=(H[0],H[1],x,H[3])) for x in [Q('0.50'),Q('0.10'),Q('0.04')]]
    cases+=[dict(id='T'+str(x),P=T,H=[z*Q(x) for z in T]) for x in ['.0012','.00128','.0013','.0016']]
    memo={};out=[]
    for row in cases:
        p,h=row['P'],row['H'];k=tuple(map(Q,list(p)+list(h)))
        if k not in memo:
            memo[k]=prove(p,h)
            print(row['id'],memo[k]['certified'],memo[k].get('edges'),memo[k].get('segments'),flush=True)
        out.append(dict(id=row['id'],P=list(map(str,p)),H=list(map(str,h)),**memo[k]))
    (ROOT/'results/contact.json').write_text(json.dumps(out,indent=2)+'\n')

