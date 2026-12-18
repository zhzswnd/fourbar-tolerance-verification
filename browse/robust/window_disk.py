"""Independent disturbances at BOTH settings. Exact rational bounds in millidegrees."""
from pathlib import Path
from fractions import Fraction as Q
from functools import lru_cache
import sys,math
root=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(root/'methods'),str(root/'code')]
from degrees import tangent_bounds
from contact import I,S,unit,dot,rot,one,two
@lru_cache(None)
def sine(k):
    if not k:return I(0)
    t=I(*tangent_bounds(Q(abs(k),1000),56))
    sn=two*t/(one+t*t)
    return sn if k>0 else -sn
def outer(v):
    k=math.floor(math.degrees(math.asin(v.l/S))*1000)
    j=math.ceil(math.degrees(math.asin(v.r/S))*1000)
    while sine(k).r>=v.l:k-=1
    while sine(j).l<=v.r:j+=1
    assert -90000<k<=j<90000
    return k,j
def test(um,n=512,a=20,b=80,c=100):
    r=Q(um,1000)
    H=Q('0.004364')
    assert tangent_bounds('0.5',56)[1]<H
    assert min(a,b-r,c)>0 and r>=0 and 75-a>abs(b-c)+r and 85+a<b+c-r
    cells={80:[],85:[]}
    for i in range(n):
        t=I(H*(2*i-n)/n,H*(2*i+2-n)/n)
        u=((one-t*t)/(one+t*t),two*t/(one+t*t))
        for j in (-1,1):
            # minimum contrast when b at d is maximal and b at 75 minimal
            e0=unit([75,a,b-j*r,c],u)
            for d in cells:
                e=unit([d,a,b+j*r,c],u)
                assert dot(e0,e).l>0
                cells[d].append(dot(rot(e0),e))
    return [outer(I.raw(min(x.l for x in v),max(x.r for x in v))) for v in cells.values()]
def main():
    if not __debug__:raise ValueError("enable assertions")
    print('rho_um E80_mdeg E85_mdeg (strict outer bounds)')
    if len(sys.argv)>1:
        import csv
        with open(sys.argv[1],encoding='utf-8-sig',newline='') as f:
            row,=list(csv.DictReader(f))
        dims={k:Q(row[k+'_mm']) for k in 'abc'}
        print('Fixed input dimensions only. Setting and metrology errors excluded.',dims)
        for r in (0,5,10,20,50):
            a,b=test(r,**dims)
            print(r,a,b,'GUARANTEED' if a[1]<=-100 and b[0]>=-100 and b[1]<=100 else 'UNRESOLVED')
        return
    for r in (0,5,10,20,50):
        a,b=test(r)
        print(r,a,b)
        if not r:assert a[1]<=-133 and b[0]>=-55 and b[1]<=55
        if r<=20:assert a[1]<=-100 and b[0]>=-100 and b[1]<=100
    # Separate, attained counterexample for 50 um at theta=0
    u=I(1),I(0)
    e=unit([75,20,Q('80.05'),100],u)
    f=unit([80,20,Q('79.95'),100],u)
    assert dot(e,f).l>0 and dot(rot(e),f).l>sine(-100).r
    print('50 um: E80 at zero with opposite extremes',outer(dot(rot(e),f)))
if __name__=='__main__':main()

