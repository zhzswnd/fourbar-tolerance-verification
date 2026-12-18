"""Check proposed isolating intervals by integer signed polynomial remainders.
Only the proposal stage imports the solver. Coefficients in descending order.
No reliance on factorization, reported multiplicities or numerical tolerances."""
from fractions import Fraction as Q
from math import gcd
from functools import lru_cache,reduce
from pathlib import Path
import sys,json
ROOT=Path(__file__).resolve().parents[1]
def trim(p):
    i=0
    while i<len(p) and not p[i]:i+=1
    if i==len(p):return ()
    d=gcd(*p[i:])
    return tuple(x//d for x in p[i:])
def deriv(p):
    return trim(tuple((len(p)-i-1)*x for i,x in enumerate(p[:-1])))
def mod(a,b):
    while a and len(a)>=len(b):
        s=1 if b[0]>0 else -1
        a=trim(tuple(x*abs(b[0])-s*a[0]*(b[i] if i<len(b) else 0) for i,x in enumerate(a)))
    return a
def pgcd(a,b):
    while b:a,b=b,mod(a,b)
    return a
@lru_cache(maxsize=20000)
def chain(p):
    q=[p,deriv(p)]
    if not q[1]:return q[:1]
    while True:
        r=mod(*q[-2:])
        if not r:return q
        q.append(tuple(-x for x in r))
def sign(p,t,side=0):
    if t is None:return (1 if p[0]>0 else -1)*side**(len(p)-1)
    a,b=t.numerator,t.denominator
    v,h=0,1
    for i in p:v=v*a+i*h;h*=b
    if v or not side:return (v>0)-(v<0)
    return side*sign(deriv(p),t,side)
def variations(p,t,s):
    z=[sign(a,t,s) for a in chain(p)]
    return sum(a!=b for a,b in zip(z,z[1:]))
def count(p,l=None,r=None):
    if l==r and l is not None:return int(sign(p,l)==0)
    return variations(p,l,-1)-variations(p,r,1)
def verify(polys,roots):
    # Count *distinct* roots, including endpoints. Apply the same test to
    # successive derivatives at an isolated root via gcd with the original.
    for (l,r),m in roots:assert l<=r and m and all(0<=i<len(polys) and w>0 for i,w in m.items())
    assert all(q[0][1]<s[0][0] for q,s in zip(roots,roots[1:]))
    for i,p in enumerate(polys):
        used=[(l,r,m[i]) for (l,r),m in roots if i in m]
        assert len(used)==count(p)
        for l,r,w in used:
            assert count(p,l,r)==1
            a=p
            for k in range(1,w+1):
                a=deriv(a);assert a
                assert count(pgcd(p,a),l,r)==int(k<w)
    for (l,r),m in roots:
        if len(m)>1:assert count(reduce(pgcd,(polys[i] for i in m)),l,r)==1
def selftest():
    p=[(1,0,-1),(1,-2,1),(1,-1)]
    good=[((Q(-1),Q(-1)),{0:1}),((Q(0),Q(2)),{0:1,1:2,2:1})]
    verify(p,good)
    for bad in [good[1:],good[:1]+[((Q(0),Q(2)),{0:1,1:1,2:1})],good[:1]+[((Q(2),Q(3)),good[1][1])]]:
        try:verify(p,bad)
        except AssertionError:continue
        raise ArithmeticError('mutation accepted')
    try:verify([(1,-1),(1,-2)],[((Q(0),Q(3)),{0:1,1:1})])
    except AssertionError:return
    raise ArithmeticError('false shared root')
if __name__=='__main__':
    if not __debug__:raise ValueError('Enable assertions')
    selftest()
    sys.path.insert(0,str(ROOT/'methods'))
    import endpoint as api
    original=api.sp.intervals
    def check(pols,**kwargs):
        roots=original(pols,**kwargs)
        polys=[tuple(map(int,p.all_coeffs())) for p in pols]
        verify(polys,[((Q(str(l)),Q(str(r))),dict(m)) for (l,r),m in roots])
        stats['lists']+=1;stats['polys']+=len(pols);stats['groups']+=len(roots)
        return roots
    api.sp.intervals=check
    data=[]
    for f in ['inputs','controls']:
        for c in json.loads((ROOT/'methods'/(f+'.json')).read_text()):
            stats=dict(id=c['id'],lists=0,polys=0,groups=0)
            result=api.decide(api.centered(c) if 'P' in c else c)
            stats['status']=result['status']
            data.append(stats)
            print(stats,flush=True)
    grid=json.loads((ROOT/'design/grid.json').read_text())
    designs=[[Q(x,50) for x in row['h']] for row in grid['full_queries'] if row['ok']]
    designs.append(json.loads((ROOT/'design/bound.json').read_text())['p'])
    for i,h in enumerate(designs):
        stats=dict(id='design'+str(i+1),lists=0,polys=0,groups=0)
        c=api.centered(dict(P=[254,108,'279.4','270.5'],H=h,tau='1/300'))
        result=api.decide(c)
        stats['status']=result['status']
        assert stats['status']=='PASS'
        data.append(stats)
        print(stats,flush=True)
    (ROOT/'results/sturm.json').write_text(json.dumps(data,indent=2)+'\n')


