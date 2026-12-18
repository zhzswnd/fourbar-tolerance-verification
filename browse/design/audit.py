"""Independent dominance/rejection check on the full grid, with standard library only.
The optional --passes cross-checks all selected feasible designs using the unreduced solver.
"""
from fractions import Fraction as Q
from itertools import product
from math import lcm,isqrt
from pathlib import Path
from functools import lru_cache
import csv,json,sys
if not __debug__:raise RuntimeError('Enable assertions')
out=Path(__file__).resolve().parent
P=(12700,5400,13970,13525)
K=lcm(*range(1,26))
def load(name):
    with (out/(name+'.csv')).open() as f:
        for row in csv.DictReader(f):
            h=tuple(int(row[key]) for key in 'dabc')
            assert all(1<=i<=j for i,j in zip(h,(25,15,25,25)))
            w=Q(row['weight'])
            assert sum(h)==50*Q(row['S'])
            assert Q(row['J'])==sum(50*u/v for u,v in zip([Q(1),Q(1),w,Q(1)],h))
            yield h,w
@lru_cache(None)
def probe(t):
    # Nominal upper branch with unit denominator R; bound trial coordinates by endpoints.
    D,A,B,C=P
    x,y=(1-t*t)/(1+t*t),2*t/(1+t*t)
    a,b=D-A*x,-A*y
    R=a*a+b*b
    k=(B*B-R-C*C)/(2*C)
    S=10**38
    n=isqrt(int((R-k*k)*S*S))
    vals=[]
    for m in (n,n+1):
        u=(k*a-Q(m,S)*b)/R
        v=(k*b+Q(m,S)*a)/R
        assert v>0
        ex=(89999*u+600*v)/90001
        ey=(89999*v-600*u)/90001
        assert ey>0
        vals.append((x,y,ex,ey))
    den=lcm(*(w.denominator for seq in vals for w in seq))
    return den,[[int(v*den) for v in seq] for seq in vals]
def rejects(h,t):
    d,a,b,c=[p+s*z for p,s,z in zip(P,(-1,1,1,-1),h)]
    den,vals=probe(t)
    # Norm squared is convex in the square root, so endpoint maxima suffice.
    return all((d*den-a*x+c*ex)**2+(-a*y+c*ey)**2<(b*den)**2 for x,y,ex,ey in vals)
front=list(load('front'))
weights=list(load('weights'))
assert [w for h,w in weights]==[Q(1,4),Q(1,2),Q(1),Q(2),Q(4)]
used={h for h,w in front+weights}
base=lambda h:K//h[0]+K//h[1]+K//h[3]
def J(h,w):return base(h)*w.denominator+(K//h[2])*w.numerator
best=[(w.denominator,w.numerator,J(h,w)) for h,w in weights]
pairs=[(sum(h),J(h,w)) for h,w in front]
assert all(w==1 for h,w in front)
assert all(x>u and y>v for (x,y),(u,v) in zip(pairs,pairs[1:]))
queries=json.loads((out/'grid.json').read_text())['full_queries']
assert used=={tuple(q['h']) for q in queries if q['ok']}
phases={}
for q in queries:
    if not q['ok']:
        chart,side,kind,params,cell=q['witness']
        assert (chart,side,kind,cell[0])==(1,-1,'vertex','open')
        t=(Q(cell[1])+Q(cell[2]))/2
        assert rejects(q['h'],t)
        phases[tuple(q['h'])]=t
dominated=rejected=0
for h in product(range(1,26),range(1,16),range(1,26),range(1,26)):
    S=sum(h)
    z=base(h)
    b=K//h[2]
    if any(s>=S and j<=z+b for s,j in pairs) and all(i*z+k*b>=minimum for i,k,minimum in best):
        dominated+=1
    else:
        assert rejects(h,phases.get(h,Q(1,5))),h
        rejected+=1
assert dominated+rejected==234375
print('Exact dominance or tie in all objectives',dominated)
print('Other allocations with an exact lower-trial rejection',rejected)
print('Grid candidates requiring a full-cycle pass',len(used))
if '--passes' in sys.argv:
    sys.path.insert(0,str(out.parent/'code'/'scripts'))
    from check4r import Box,direct
    for h in sorted(used):
        r=direct(Box.from_lists(P,h),Q(1,300))
        assert r.ok
        print(h,r,flush=True)
    p=json.loads((out/'bound.json').read_text())['p']
    r=direct(Box.from_lists([Q(v,50) for v in P],p),Q(1,300))
    assert r.ok
    print('Continuous certificate',r)
print('PASS')

