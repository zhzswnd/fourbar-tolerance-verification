"""Rational length endpoints, distinct half-angle tangents, and optional unit phase.
Matches the V9 enumeration. Select the unreduced or factored residual on the same API.
All dimensions and angular tangents are integer or rational strings. Positive angles < pi.
"""
import sys, json, math
from fractions import Fraction as F
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'code'))
from sextic import Residual, Sextic, Signs, Box, items, one, t, PL
import sympy as sp

def rat(x):
    if type(x) not in (int,str,F):raise TypeError('supply exact rationals as strings, Fractions or integers')
    return F(x)

def centered(c):
    p,h=[tuple(map(rat,c[k])) for k in ('P','H')]
    if len(p)!=4 or len(h)!=4 or min(h)<0:raise ValueError('invalid dimensions')
    return dict(box=dict(p=p,l=[x-y for x,y in zip(p,h)],u=[x+y for x,y in zip(p,h)]),
                plus=c['tau'],minus=c['tau'])

def make_box(b):
    p,l,u=[tuple(map(rat,b[k])) for k in ('p','l','u')]
    if not (len(p)==len(l)==len(u)==4 and all(x<=y<=z for x,y,z in zip(l,p,u))):
        raise ValueError('invalid nominal or interval ordering')
    if min(l)<=0 or l[0]-u[1]<=max(u[2]-l[3],u[3]-l[2]) or l[2]+l[3]<=u[0]+u[1]:return None
    m=math.lcm(*(x.denominator for x in p+l+u))
    P,L,U=[tuple(int(x*m) for x in a) for a in (p,l,u)]
    return Box(P,tuple(max(y-x,z-y) for x,y,z in zip(L,P,U)),tuple(zip(L,U))),m

def charts(phase):
    if phase is None:
        yield 1,None
        yield -1,None
    else:
        x,y=map(rat,phase)
        if x*x+y*y!=1:raise ValueError('phase must be a rational unit vector')
        j=1 if x>=0 else -1
        yield j, j*y/(1+j*x)

def walk(C,param):
    if param is None:
        yield from C.cells()
    else:
        z=sp.Rational(param.numerator,param.denominator)
        yield [int(sp.sign(p.eval(z))) for p in C.index],('fixed',str(param))

def decide(case,degree=6,walker=walk,chart=None,edges=True):
    box=make_box(case['box'])
    if box is None:return dict(status='INVALID')
    obj,scale=box
    plus,minus=rat(case['plus']),rat(case['minus'])
    if min(plus,minus)<=0:raise ValueError('positive tangents required')
    Resid={12:Residual,6:Sextic}[degree]
    deg=n=cells=0
    for j,param in charts(case.get('phase')):
        if chart is not None and j!=chart:continue
        X,Y=j*(one-t*t),2*j*t
        for s,tau in [(1,plus),(-1,minus)]:
            r=Resid(obj.ref,tau,X,Y,PL,s)
            for kind,q,tests in items(obj,r,s,edges):
                C=Signs()
                gates=[]
                for f,g in tests:
                    if degree==12:
                        gates.append(C.simple(f,g,r.H))
                    else:
                        E=(f*f-g*g*r.H).exquo(r.R)
                        if f.degree()>4 or g.degree()>2 or E.degree()>6:raise ArithmeticError('degree certificate')
                        gates.append(C.radical(C.base(f),C.base(g),C.base(r.H),C.base(E)))
                n+=1
                deg=max(deg,max(p.degree() for p in C.index))
                for signs,region in walker(C,param):
                    cells+=1
                    if all(k(signs)>0 for k in gates):
                        return dict(status='REJECT',witness=[j,s,kind,list(map(lambda x:str(F(x,scale)),q)),region],degree=deg,cells=cells,candidates=n)
    return dict(status='PASS',degree=deg,cells=cells,candidates=n)

if __name__=='__main__':
    x=json.loads(Path(sys.argv[1]).read_text())
    if 'P' in x:x=centered(x)
    print(json.dumps(decide(x),indent=2))

