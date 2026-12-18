"""Independent closed-box upper/lower certificate. Pure rational arithmetic,
no calls to closure code, root isolation, or floating point routines."""
from fractions import Fraction as Q
from itertools import product
from math import comb
from functools import lru_cache
from collections import Counter

class P(tuple):
    def __new__(cls,*a):
        while len(a)>1 and not a[-1]:a=a[:-1]
        return super().__new__(cls,map(Q,a))
    def __neg__(self):return P(*(-x for x in self))
    def __add__(self,b):
        if not isinstance(b,P):b=P(b)
        t=[Q(0)]*max(len(self),len(b))
        for p in (self,b):
            for i,x in enumerate(p):t[i]+=x
        return P(*t)
    __radd__=__add__
    def __sub__(self,b):return self+(-b)
    def __rsub__(self,b):return -self+b
    def __mul__(self,b):
        if not isinstance(b,P):b=P(b)
        t=[Q(0)]*(len(self)+len(b)-1)
        for i,x in enumerate(self):
            for j,y in enumerate(b):t[i+j]+=x*y
        return P(*t)
    __rmul__=__mul__

@lru_cache(None)
def basis(n,l,r):
    # Coefficient of x^j in (l+r*x)^i (1+x)^(n-i)
    return [[sum(comb(i,k)*l**(i-k)*r**k*comb(n-i,j-k)
                 for k in range(max(0,j+i-n),min(i,j)+1))
             for i in range(n+1)] for j in range(n+1)]
@lru_cache(None)
def sign(p,l,r):
    z=[sum(a*b for a,b in zip(p,row)) for row in basis(len(p)-1,l,r)]
    return (min(z)>=0,max(z)<=0)
def gate(f,g):return f,g,f*f-H*g*g
def blocked(test,l,r):
    f,g,d=test
    return ((sign(f,l,r)[1] and (sign(g,l,r)[1] or sign(d,l,r)[0]))
            or (sign(g,l,r)[1] and sign(d,l,r)[1]))
def prove(tests,l,r,k=0):
    if any(blocked(test,l,r) for test in tests):
        leaves[k]+=1
        return
    if k>=32:raise ArithmeticError((l,r))
    m=(l+r)/2
    prove(tests,l,m,k+1)
    prove(tests,m,r,k+1)
def check(tests):
    for l in (-1,0):prove(tests,Q(l),Q(l+1))
    counts[len(tests)]+=1

if __name__=='__main__':
    if not __debug__:raise ValueError('assertions required')
    D,A,B,C=map(Q,['504/5','126/5','65','65'])
    ends=[(v-h,v+h) for v,h in zip((D,A,B,C),map(Q,['8/5','2/5','5/21','5/21']))]
    cg,sg=Q(220,221),Q(21,221)
    # pi: exact nominal and actual closure and rotation
    d,a,b,c=[z[i] for z,i in zip(ends,(1,1,0,0))]
    x,y=Q(-63,65),Q(16,65)
    m,n=Q(-84,85),Q(13,85)
    assert x*x+y*y==m*m+n*n==1 and x*cg-y*sg==m and x*sg+y*cg==n
    assert (D+A+C*x)**2+(C*y)**2==B**2 and (d+a+c*m)**2+(c*n)**2==b**2
    counts,leaves=Counter(),Counter()
    L=P(1,0,1)
    for chart in (-1,1):
        U,V=chart*P(1,0,-1),chart*P(0,2)
        X,Y=D*L-A*U,-A*V
        R=(D*D+A*A)*L-2*D*A*U
        K=R+(C*C-B*B)*L
        H=4*C*C*R*L-K*K
        M=2*C*R*L*L
        for direction in (-1,1):
            Zx,Zy=cg*X-direction*sg*Y,cg*Y+direction*sg*X
            def formula(q,j=None):
                d,a,b,c=q
                def expand(one,ex,ey):
                    di=one*(d*M-a*U*(2*C*R*L))+c*L*ex
                    ue=U*ex+V*ey
                    f=one*((d*d+a*a+c*c-b*b)*M-2*d*a*U*(2*C*R*L))+2*c*(d*L*ex-a*ue)
                    return f,{None:P(0),0:di,1:one*(a*M-d*U*(2*C*R*L))-c*ue,
                              3:one*c*M+d*L*ex-a*ue}[j]
                (f,g),(u,v)=expand(1,-K*Zx,-K*Zy),expand(0,-Zy,Zx)
                if j is None:return [gate(direction*f,direction*u)]
                w=ends[j][1]-ends[j][0]
                return [gate(-g,-v),gate(g+w*M,v),gate(g*g+H*v*v-M*f,2*g*v-M*u)]
            for q in product(*ends):check(formula(q))
            if direction==-1:
                for j in (0,1,3):
                    for q in product(*(e[:1] if i==j else e[1:] if i==2 else e
                                       for i,e in enumerate(ends))):check(formula(q,j))
    assert counts=={1:64,3:24}
    print('4D equality at pi, tau=1/21. Closed tests by gate count:',dict(counts),
          'certified leaves by bisection depth:',dict(leaves))
