"""Direct radian brackets for M, MV and their difference using exact rational arithmetic.
No V3/V5/V6/V7 helper is called. Requires standard Python 3.9+ only."""
from pathlib import Path
from itertools import product
from fractions import Fraction as Q
from math import isqrt
import json
from decimal import Decimal
here=Path(__file__).resolve().parent
data=here/'replay'/'data'
if not data.exists():data=here
S=10**80
def floor(q):
    return (q*S)//1
def ceil(q):
    return -floor(-q)
def asin_pos(x):
    assert 0<=x<=Q(1,3)
    # S*nth_term of asin(x), n=0,...; ratio <= x*x <= 1/9.
    xx=x*x
    l,r=floor(x),ceil(x)
    lo,hi=l,r
    for n in range(100):
        ratio=(2*n+1)**2*xx/((2*n+2)*(2*n+3))
        l,r=(l*ratio)//1,-((-r*ratio)//1)
        lo+=l;hi+=r
    # Tail from term 101 <= term 100 * (1/9)/(1-1/9) <= r / 8.
    return lo,hi+(r+7)//8
def acos_center(l,r):
    # acos(x)-pi/2 = asin(-x); these examples have negative cosines
    assert -Q(1,3)<=l<=r<0
    return asin_pos(-r)[0],asin_pos(-l)[1]
def baseline(d,b,c):
    return (b*b-d*d-c*c)/(2*d*c)
def displacement(d,a,c):
    return (a*a+2*a*(d+c))/(2*d*c)
def phase_free(q):
    d,a,b,c=q
    z=baseline(d,b,c)
    e=displacement(d,a,c)
    return acos_center(z-e,z+e)
def error(pair,ref):
    lo,hi=pair[0]-ref[1],pair[1]-ref[0]
    return max(0,lo,-hi),max(abs(lo),abs(hi))
def decimalout(x,upper):
    # Outward rounded to 15 significant digits.
    w=len(str(abs(x)))-15
    assert w>=0
    k=10**w
    z=-((-x)//k) if upper else x//k
    return str(Decimal(z).scaleb(w-80))
def interval(l,r):
    assert 0<l<=r
    return [decimalout(l,False),decimalout(r,True)]
def audit(y):
    P=tuple(map(Q,y['P']));H=tuple(map(Q,y['H']))
    L=[a-b for a,b in zip(P,H)];U=[a+b for a,b in zip(P,H)]
    assert min(*H,*L)>0 and L[0]>max(U[2],U[3]) and L[3]<Q(y['Wc'])<U[3]
    corners=list(product(*zip(L,U)))
    for d,a,b,c in corners:assert d-a>abs(b-c) and d+a<b+c
    ref=phase_free(P)
    verts=[error(phase_free(v),ref) for v in corners]
    vlo,vhi=[max(i) for i in zip(*verts)]
    w=[L[0],U[1],U[2],Q(y['Wc'])]
    wlo,whi=error(phase_free(w),ref)
    # Global cosine bound with zero crank. Minimum at d_max,b_min
    # and a rocker endpoint by concavity. Upper bound by AM-GM.
    lo=min(baseline(U[0],L[2],c) for c in [L[3],U[3]])
    t=1-(U[2]/L[0])**2
    hi=-Q(isqrt((t*S*S)//1),S)
    e=(U[1]**2+2*U[1]*(U[0]+U[3]))/(2*L[0]*L[3])
    top=error(acos_center(lo-e,hi+e),ref)[1]
    assert vhi<wlo<=whi<=top
    return dict(case=y.get('id',y.get('s')),max_relative_halfwidth=str(max(v/u for u,v in zip(P,H))),
                vertices_rad=interval(vlo,vhi),witness_rad=interval(wlo,whi),
                whole_rad=interval(wlo,top),gap_rad=interval(wlo-vhi,top-vlo))
base=dict(id='V6',P=['1.00806','2e-12','.984156','.269008'],H=['.00806','1e-12','.000004','.091758'],Wc='.177280')
def read(name):return json.loads((data/name).read_text())
rows=[audit(y) for y in [base,read('family_lean_box.json'),*read('family_data.json')]]
for y in rows:print(y['case'],*y['gap_rad'])
(here.parent/'results/gap_intervals.json').write_text(json.dumps(rows,indent=2)+'\n',encoding='utf8')

