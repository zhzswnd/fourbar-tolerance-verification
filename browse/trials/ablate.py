"""Nested exact algorithms. The vertices-only option requires a separate
valid equality certificate and a symmetric full-cycle query for sound use."""
from pathlib import Path
import sys
from itertools import product
from fractions import Fraction as F
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'methods'))
from endpoint import (make_box,centered,rat,Residual,Sextic,Signs,one,t,PL,
                      charts,walk,sp)

def candidates(obj,r,side,prune,vertices):
    di,ai,bi,ci=obj.ends
    b=bi[0] if side>0 else bi[1]
    prune=prune and all(l<h for l,h in obj.ends)
    omit=(0 if side>0 else 1)
    for d,a,c in product(di,ai,ci):
        if prune and d==di[omit] and c==ci[omit]:continue
        q=(d,a,b,c)
        yield 'vertex',q,r.vertex(q,side)
    if not vertices and side<0:
        dims=(di,ai,ci)
        for k,(l,h) in enumerate(dims):
            for q in product(*(dims[i] for i in range(3) if i!=k)):
                if prune and ((k==0 and q[1]==ci[1]) or
                              (k==1 and q==(di[1],ci[1])) or
                              (k==2 and q[0]==di[1])):continue
                yield ('ground','crank','rocker')[k],q,r.edge(k,q,b,l,h)

def open_walk(C):
    pols=list(C.index)
    signs=[(-1)**p.degree() for p in pols]
    roots=sp.intervals(pols,strict=True,fast=True)
    counts=[0]*len(pols)
    for _,mult in roots:
        for j,m in mult.items():counts[j]+=m
    if not all((p.degree()-n)%2==0 and p.degree()>=n for p,n in zip(pols,counts)):raise ArithmeticError
    prev=None
    for (l,r),mult in roots:
        if prev is not None and not prev<l:raise ArithmeticError
        if C.left(signs)>0 and C.right(signs)<0:
            yield signs[:],('open',str(prev),str(l))
        for j,m in mult.items():
            if m%2:signs[j]*=-1
        prev=r
    if not all(s==1 for s in signs):raise ArithmeticError

def solve(case,degree=6,prune=False,opens=False,vertices=False):
    box=make_box(case['box'])
    if box is None:return dict(status='INVALID')
    obj,scale=box
    plus,minus=rat(case['plus']),rat(case['minus'])
    if min(plus,minus)<=0:raise ValueError('positive tangents required')
    if vertices and (plus!=minus or case.get('phase') is not None):
        raise ValueError('vertex peak is a symmetric full-cycle shortcut')
    Resid={12:Residual,8:Sextic,6:Sextic}[degree]
    deg=n=cells=0
    for j,param in charts(case.get('phase')):
        X,Y=j*(one-t*t),2*j*t
        for s,tau in [(1,plus),(-1,minus)]:
            r=Resid(obj.ref,tau,X,Y,PL,s)
            for kind,q,tests in candidates(obj,r,s,prune,vertices):
                C=Signs()
                gates=[]
                for f,g in tests:
                    if degree==12:
                        gates.append(C.simple(f,g,r.H))
                    else:
                        E=f*f-g*g*r.H
                        if degree==6:E=E.exquo(r.R)
                        if f.degree()>4 or g.degree()>2 or E.degree()>degree:raise ArithmeticError('degree certificate')
                        gates.append(C.radical(C.base(f),C.base(g),C.base(r.H),C.base(E)))
                n+=1
                deg=max(deg,max(p.degree() for p in C.index))
                steps=open_walk(C) if opens and param is None else walk(C,param)
                for signs,region in steps:
                    cells+=1
                    if all(k(signs)>0 for k in gates):
                        return dict(status='REJECT',witness=[j,s,kind,list(map(lambda x:str(F(x,scale)),q)),region],degree=deg,cells=cells,candidates=n)
    return dict(status='PASS',degree=deg,cells=cells,candidates=n)

settings={"D12":(12,False,False),"D8":(8,False,False),"D6":(6,False,False),
          "P6":(6,True,False),"O6":(6,True,True)}

