"""A degree-six switch of acceptance over the entire dimension box at a fixed phase.
Run with python -B full_boundary.py (no -O). No phase root isolation is needed.
"""
from pathlib import Path

from sextic import Box,Q,Sextic,one,t,PL,items
from check4r import fixed
from collections import Counter
import json

b=Box.from_lists([10,2,8,10],[1]*4)
tau=Q(1,5)
l,u=Q(9,64),Q(10,64)
assert fixed(b,tau,l).ok
assert not fixed(b,tau,u).ok
print('left',fixed(b,tau,l))
print('right',fixed(b,tau,u))
h=-56124*t**6+47520*t**5-119255*t**4+93000*t**3-51154*t**2+26760*t-2999

def sign(x):
    return 1 if x>0 else -1 if x<0 else 0

def rad(a,c,H):
    assert H>0
    x,y=sign(a),sign(c)
    if x*y>=0:return x or y
    return x*sign(a*a-c*c*H)

def transform(poly):
    return sum((int(v)*(t*10+9*one)**k*(64*(t+one))**(6-k)
                for (k,),v in poly.terms()),0*one)

rows=[]
changed=[]
for j in (1,-1):
    r=Sextic(b.ref,tau,one-t*t,2*t,PL,j)
    print('R,H',r.R,r.H)
    for kind,q,tests in items(b,r,j,True):
        states=[True,True]
        for i,(f,g) in enumerate(tests):
            D=(f*f-g*g*r.H).exquo(r.R)
            content,N=D.primitive()
            assert content>0 and N.degree()<=6
            m=transform(N)
            assert m.degree()==6 and m.nth(0)!=0
            seq=[sign(x) for x in m.all_coeffs() if x]
            count=sum(x!=y for x,y in zip(seq,seq[1:]))
            s=[rad(f.eval(z),g.eval(z),r.H.eval(z)) for z in (l,u)]
            for k in range(2): states[k]&=s[k]>0
            rows.append(dict(side=j,kind=kind,parameters=q,condition_index=i,
                             endpoint_signs=s,variations=count,
                             descending_primitive=list(map(int,N.all_coeffs())),
                             descending_transformed=list(map(int,m.all_coeffs()))))
            if count:
                assert (j,kind,q,i)==(-1,'vertex',(9,3,9,9),1)
                assert count==1 and N==h and s==[-1,1]
                assert h.eval(l)<0<h.eval(u)
                print('unique changing predicate:',j,kind,q,i)
                print('f,g',f,g)
                print('content, primitive',content,N)
                print('transformed',m)
                print('endpoint signs',s)
            else:
                assert s[0]==s[1] and s[0]!=0
        if any(states): changed.append((j,kind,q,states))

assert changed==[(-1,'vertex',(9,3,9,9),[False,True])]
cnt=Counter(r['variations'] for r in rows)
assert cnt=={0:91,1:1}
print('changes',cnt,'violating candidates',changed)
with open(Path(__file__).resolve().with_name('boundary_predicates.json'),'w',encoding='utf-8') as fp:
    json.dump(rows,fp,indent=2)
p=h.set_modulus(23).monic()
x=t.set_modulus(23)
print('monic reduction',p)
assert p.degree()==6
q=x
for k in range(1,7):
    q=(q**23).rem(p)
    print('Frobenius',k,q)
    if k in (2,3):
        print('gcd',p.gcd(q-x))
        assert p.gcd(q-x).degree()==0
assert q==x
print('PASS. The full-box fixed-phase acceptance changes at an irreducible degree-six root.')



