"""Exact decision for rational data, no mesh and no guessed active phase.
Python 3.9+, sympy 1.14.0. Integer dimensions in a common unit.
"""
from itertools import product
from fractions import Fraction
from pathlib import Path
import sympy as sp
import csv
import sys

x=sp.Symbol('x')
t=sp.Poly(x,x,domain=sp.ZZ)
one=sp.Poly(1,x,domain=sp.ZZ)
zero=one*0
L=one+t*t

def need(p):
    if not p: raise ValueError("failed certificate precondition")
def sign(c):
    return 1 if c>0 else -1 if c<0 else 0

class Signs:
    """Every compiled test is evaluated in {-1,0,+1} over sign cells."""
    def __init__(self):
        self.index={}
        self.left=self.base(t+1)
        self.right=self.base(t-1)
    def base(self,p):
        if p.is_zero:return lambda s:0
        c=sign(p.LC())
        if p.degree()==0:return lambda s:c
        p=p.primitive()[1]*c
        i=self.index.setdefault(p,len(self.index))
        return lambda s:c*s[i]
    @staticmethod
    def radical(a,b,k,n):
        def f(s):
            A=a(s);B=b(s) if k(s)>0 else 0
            if B==0:return A
            if A==0 or A==B:return B
            return A*n(s)
        return f
    def simple(self,a,b,K):
        return self.radical(self.base(a),self.base(b),self.base(K),self.base(a*a-b*b*K))
    def two(self,a,b,c,d,H,K):
        # (a+b sqrt H) + (c+d sqrt H) sqrt K
        f=a*a+b*b*H-(c*c+d*d*H)*K
        g=2*(a*b-c*d*K)
        return self.radical(self.simple(a,b,H),self.simple(c,d,H),self.base(K),self.simple(f,g,H))
    def cells(self):
        pols=list(self.index)
        signs=[(-1)**p.degree() for p in pols]
        # Include endpoints among the isolated roots; keep repeated roots.
        roots=sp.intervals(pols,strict=True,fast=True)
        counts=[0]*len(pols)
        for (l,r),mult in roots:
            for j,m in mult.items():
                counts[j]+=m
        need(all((p.degree()-n)%2==0 and p.degree()>=n for p,n in zip(pols,counts)))
        prev=None
        for (l,r),mult in roots:
            if prev is not None:need(prev<l)
            if self.left(signs)>0 and self.right(signs)<0:
                yield signs[:],('open',str(prev),str(l))
            at=signs[:]
            for j,m in mult.items():
                at[j]=0
                if m%2: signs[j]*=-1
            if self.left(at)>=0 and self.right(at)<=0:
                yield at,('root',str(l),str(r))
            prev=r
        need(all(q==1 for q in signs))

def rotate(v):return -v[1],v[0]
def dot(v,w):return v[0]*w[0]+v[1]*w[1]
def fixed(p,X,Y):
    d,a,b,c=p
    Z=(d*L-a*X,-a*Y)
    R=(d*d+a*a)*L-2*d*a*X
    T=R+(c*c-b*b)*L
    H=4*c*c*R*L-T*T
    return tuple(-T*z for z in Z),rotate(Z),H,2*c*R*L

def candidates(bounds,X,Y,edges):
    for p in product(*bounds):
        yield 'vertex',p,fixed(p,X,Y),[]
    if not edges:return
    B=bounds[2][1]
    for a,c in product(bounds[1],bounds[3]):
        M=B*L+a*Y
        K=c*c*L*L-M*M
        low,high=bounds[0]
        tests=[(a*X-low*L,one),(high*L-a*X,-one)]
        yield 'ground',(a,B,c),((zero,M),(-one,zero),K,c*L),tests
    for d,c,k in product(bounds[0],bounds[3],(-1,1)):
        M=k*B*L+d*Y
        K=c*c*L*L-M*M
        low,high=bounds[1]
        tests=[(d*X-low*L,-k*one),(high*L-d*X,k*one)]
        yield 'crank',(d,B,c,k),((-M*Y,M*X),(-k*X,-k*Y),K,c*L*L),tests
    for d,a in product(bounds[0],bounds[1]):
        Z=(d*L-a*X,-a*Y)
        R=(d*d+a*a)*L-2*d*a*X
        K=(R-B*B*L)*L
        low,high=bounds[3]
        tests=[(-low*L,one),(high*L,-one)]
        yield 'rocker',(d,a,B),(tuple(B*L*z for z in rotate(Z)),tuple(-z for z in Z),K,R*L),tests

def decide(ref,bounds,cap_cos,edges=True):
    need(isinstance(cap_cos,Fraction) and -1<cap_cos<1)
    need(all(type(v)==int and 0<l<=v<=r for v,(l,r) in zip(ref,bounds)))
    need(all(type(x)==int for b in bounds for x in b))
    for d,a,b,c in product(*bounds):
        need(d-a>abs(b-c) and d+a<b+c)
    num,den=cap_cos.numerator,cap_cos.denominator
    tested=cells=degree=0
    for side in (-1,1):
        X=side*(one-t*t);Y=2*side*t
        U,V,H,D=fixed(ref,X,Y)
        for kind,p,(W,J,K,E),tests in candidates(bounds,X,Y,edges):
            oracle=Signs()
            valid=[oracle.base(K)]+[oracle.simple(q,s,K) for q,s in tests]
            # The direction must lie in the upper half plane.
            branch=oracle.simple(W[1],J[1],K)
            cmp=oracle.two(den*dot(U,W)-num*D*E,den*dot(V,W),den*dot(U,J),den*dot(V,J),H,K)
            tested+=1
            degree=max(degree,max(f.degree() for f in oracle.index))
            for s,where in oracle.cells():
                cells+=1
                if any(test(s)<0 for test in valid) or branch(s)<=0:continue
                if cmp(s)<0:
                    return False,(side,kind,p,where),tested,cells,degree
    need(tested==(64 if edges else 32))
    return True,None,tested,cells,degree

def cosine(tanhalf):
    return (1-tanhalf**2)/(1+tanhalf**2)

def main():
    path=Path(__file__).resolve().parents[1]
    sys.path.insert(0,str(path/'design'))
    from verify import angle_bounds,S,data
    out=[]
    def test(key,ref,bounds,half,edges,expected):
        answer,witness,n,cells,deg=decide(ref,bounds,cosine(half),edges)
        need(answer==expected)
        row=(key,half.numerator,half.denominator,edges,answer,n,cells,deg,str(witness))
        print(*row,flush=True)
        out.append(row)
    box=((999,1001),(9,11),(600,660),(660,860))
    for use in (False,True):
        test('offset',(1000,10,600,760),box,Fraction(39,1000),use,not use)
    ref=(100,5,60,65)
    bounds=tuple((a-b,a+b) for a,b in zip(ref,(3,2,5,6)))
    test('nonacute',ref,bounds,Fraction(1,2),True,True)
    test('nonacute-small-cap',ref,bounds,Fraction(1,1000),True,False)
    with open(path/'results/allocations.csv') as f:
        for row in csv.DictReader(f):
            name=row['case']
            original,cap=data()[name]
            ref=tuple(i*10**8 for i in original)
            hs=tuple(int(Fraction(row[j])*10**9) for j in 'dabc')
            bounds=tuple((a-b,a+b) for a,b in zip(ref,hs))
            test(name,ref,bounds,Fraction(angle_bounds(cap)[0],S),True,True)
    with open(path/'supplement/decisions.csv','w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow('case numerator denominator edges feasible charts_tested sign_cells max_degree first_failure'.split())
        writer.writerows(out)
if __name__=='__main__':main()
