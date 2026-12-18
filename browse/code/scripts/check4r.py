from __future__ import annotations
"""Certified full-cycle and rational fixed-phase threshold checks for strict 4R boxes."""
from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import product
from math import lcm,isqrt
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(HERE/'legacy/v3/supplement'))
from exact import Signs, one, t, L as PL, decide as v3_decide, cosine

@dataclass(frozen=True)
class Box:
    ref: tuple
    widths: tuple
    ends: tuple

    @classmethod
    def from_lists(cls,p,h):
        p,h=tuple(Q(str(x)) for x in p),tuple(Q(str(x)) for x in h)
        if len(p)!=4 or len(h)!=4 or min(h)<=0:
            raise ValueError("four strictly positive half-widths required")
        u=lcm(*(x.denominator for x in p+h))
        p,h=tuple(int(x*u) for x in p),tuple(int(x*u) for x in h)
        bounds=tuple((x-y,x+y) for x,y in zip(p,h))
        (dl,du),(al,au),(bl,bu),(cl,cu)=bounds
        if min(dl,al,bl,cl,dl-au-max(bu-cl,cu-bl),bl+cl-du-au)<=0:
            raise ValueError("dimensions must be positive and the whole box strictly regular")
        return cls(p,h,bounds)

@dataclass(frozen=True)
class Result:
    ok: bool
    witness: object
    charts_checked: int
    sign_cells: int
    max_degree: int

def v3(box,tau,edges=True):
    ck(theta=tau)
    return Result(*v3_decide(box.ref,box.ends,cosine(tau),edges=edges))

def ck(theta):
    if not isinstance(theta,Q) or theta<=0:
        raise ValueError("positive rational tangent of half the allowance required")

def add(u,v):return u[0]+v[0],u[1]+v[1]
def scale(k,v):return k*v[0],k*v[1]
def cadd(k,u):return k+u[0],u[1]

class Residual:
    def __init__(self,ref,tau,X,Y,L,j):
        d,a,b,c=ref
        r=(d*d+a*a)*L-2*d*a*X
        T=r+(c*c-b*b)*L
        zz=(d*L-a*X,-a*Y)
        U=(-T*zz[0],-T*zz[1])
        V=(-zz[1],zz[0])
        self.H=4*c*c*r*L-T*T
        n,k=tau.numerator,tau.denominator
        cs,ss=k*k-n*n,2*j*k*n
        ax=cs*U[0]-ss*U[1]
        ay=cs*U[1]+ss*U[0]
        bx=cs*V[0]-ss*V[1]
        by=cs*V[1]+ss*V[0]
        ed=(n*n+k*k)*2*c*r*L
        self.D=L*ed
        self.ex=(L*ax,L*bx)
        self.ey=(L*ay,L*by)
        self.ux=X*ed
        self.uy=Y*ed
        self.u_e=(X*ax+Y*ay,X*bx+Y*by)
        self.ju_e=(X*ay-Y*ax,X*by-Y*bx)

    def vertex(self,q,side):
        d,a,b,c=q
        base=(d*d+a*a+c*c-b*b)*self.D-2*d*a*self.ux
        residual=cadd(base,scale(2*c,add(scale(d,self.ex),scale(-a,self.u_e))))
        return (self.ey,scale(side,residual))

    def edge(self,k,q,b,lo,hi):
        # d,a,c free in turn; the two fixed entries of q are endpoints.
        # xstar and cross are x_* and W_0 · Jv, with common positive denominator.
        if k==0:
            a,c=q
            xstar=cadd(a*self.ux,scale(-c,self.ex))
            cross=cadd(-a*self.uy,scale(c,self.ey))
        elif k==1:
            d,c=q
            xstar=cadd(d*self.ux,scale(c,self.u_e))
            cross=cadd(-d*self.uy,scale(c,self.ju_e))
        else:
            d,a=q
            xstar=add(scale(-d,self.ex),scale(a,self.u_e))
            cross=add(scale(-d,self.ey),scale(a,self.ju_e))
        # Strict interior suffices; all endpoints separately covered.
        return (self.ey,cadd(-lo*self.D,xstar),cadd(hi*self.D,scale(-1,xstar)),
                cadd(b*self.D,cross),cadd(b*self.D,scale(-1,cross)))

def items(box,res,side,edges):
    dl,al,bl,cl=box.ends
    b=bl[0] if side==1 else bl[1]
    for d,a,c in product(dl,al,cl):
        q=(d,a,b,c)
        yield 'vertex',q,res.vertex(q,side)
    if side==-1 and edges:
        p=(dl,al,cl)
        for k,axis in enumerate(p):
            for q in product(*(p[j] for j in range(3) if j!=k)):
                yield ('ground','crank','rocker')[k],q,res.edge(k,q,b,*axis)

def direct(box,tau,edges=True):
    """Exact integer-polynomial sign cells, no phase or length mesh."""
    ck(theta=tau)
    count=cells=degree=0
    for chart in (1,-1):
        X,Y=chart*(one-t*t),2*chart*t
        for side in (1,-1):
            R=Residual(box.ref,tau,X,Y,PL,side)
            for kind,q,tests in items(box,R,side,edges):
                control=Signs()
                cond=[control.simple(a,b,R.H) for a,b in tests]
                count+=1
                degree=max(degree,max(f.degree() for f in control.index))
                for statuses,phase in control.cells():
                    cells+=1
                    if all(f(statuses)>0 for f in cond):
                        return Result(False,(chart,side,kind,q,phase),count,cells,degree)
    return Result(True,None,count,cells,degree)

def sign_rad(a,b,H):
    sa=(a>0)-(a<0);sb=(b>0)-(b<0)
    if H<=0:raise ArithmeticError("invalid nominal radicand in strict box")
    if sa*sb>=0:return sa or sb
    z=a*a-b*b*H
    return sa*((z>0)-(z<0))

def fixed(box,tau,x,chart=1,edges=True):
    """Exact classification at one phase: x = tan(theta/2), rotated by pi for chart=-1."""
    ck(theta=tau)
    if chart not in (-1,1):raise ValueError("chart must be -1 or +1")
    m,n=x.numerator,x.denominator
    X,Y,L=chart*(n*n-m*m),chart*2*n*m,n*n+m*m
    count=0
    for side in (1,-1):
        R=Residual(box.ref,tau,X,Y,L,side)
        for kind,q,tests in items(box,R,side,edges):
            count+=1
            if all(sign_rad(a,b,R.H)>0 for a,b in tests):
                return Result(False,(chart,side,kind,q,str(x)),count,0,0)
    return Result(True,None,count,0,0)

def sample_rejection(box,tau):
    """Only a rejection side-test; no sampled result can certify acceptance."""
    for chart,x in ((1,Q(0)),(-1,Q(0)),(1,Q(-1)),(1,Q(1)),
                    (1,Q(-1,2)),(1,Q(1,2)),(-1,Q(-1,2)),(-1,Q(1,2))):
        z=fixed(box,tau,x,chart,edges=False)
        if not z.ok:return z.witness
    return None

@dataclass(frozen=True)
class Leak:
    eta: int
    denom_sq: int|None
    v7_denom_sq: int|None
    fixed_ground: int|None
    fixed_rocker: int|None

def leak(box,version='heron'):
    """Global angle leak caps for strict centred boxes. Units cancel."""
    (dl,du),(al,au),(bl,bu),(cl,cu)=box.ends
    g0,h,_,r=box.widths
    s=dl-au
    t=du+au
    f_d=dl if s>=cu else None
    f_c=cl if bu*bu+cl*cl>=t*t else (cu if bu*bu+cu*cu<=s*s else None)
    eta=h*h+(g0*g0 if f_d is None else 0)+(r*r if f_c is None else 0)
    ell=(s+cl)**2-bu*bu-eta
    u=bu*bu-max((s-cu)**2,(t-cl)**2)
    base=ell*u if min(ell,u)>0 else None
    if version=='v7':return Leak(eta,base,base,f_d,f_c)
    if version!='heron':raise ValueError("unknown leak bound")
    candidate=[]
    for d,a,c in product((dl,du) if f_d is None else (f_d,), (al,au),
                         (cl,cu) if f_c is None else (f_c,)):
        # Square residual derivative on each vertex's (phase, residual level)
        # rectangle. That polynomial is concave in each variable.
        for q,w in product(((d-a)**2,(d+a)**2),(bu*bu,bu*bu+eta)):
            rv=c*c
            candidate.append((4*q*rv-(w-q-rv)**2))
    better=min(candidate)
    if base is not None and better<base:
        raise ArithmeticError("structurally impossible weaker Heron enclosure")
    return Leak(eta,better if better>0 else None,base,f_d,f_c)

def upper_rad(cap,bits=80):
    """Exact outward dyadic for eta/sqrt(denom_sq)."""
    if cap.denom_sq is None:return None
    s=1<<bits;z=(cap.eta*s)**2; den=cap.denom_sq
    q=isqrt(z//den)
    if q*q*den<z:q+=1
    return Q(q,s)

def reduced_allowance(tau,cap,bits=50):
    """Downward-rounded tau' with 2*atan(tau') + true angle leak ≤ 2*atan(tau)."""
    x=upper_rad(cap)
    if x is None or x>=1:return None
    y=x/2
    tau_l=y/(1-y*y/2)
    if tau_l>=tau:return None
    d=(tau-tau_l)/(1+tau*tau_l)
    floor=1<<bits
    z=Q((floor*d.numerator)//d.denominator,floor)
    return z if z>0 else None

@dataclass(frozen=True)
class Hybrid:
    state: str
    route: str
    witness: object = None
    vertex_calls: int = 0
    exact_calls: int = 0
    reduced_tau: object = None
    leak_cap_rad: object = None

def gate(box,tau,version='v7',fallback='v3',sampling=True,vertex_solver='direct'):
    ck(theta=tau)
    if sampling:
        z=sample_rejection(box,tau)
        if z is not None:return Hybrid('REJECT','sampled-exact-vertex',z)
    cap=leak(box,version)
    rt=reduced_allowance(tau,cap)
    vr=0
    if rt is not None:
        f=direct if vertex_solver=='direct' else v3
        r=f(box,rt,edges=False)
        vr=1
        if r.ok:return Hybrid('ACCEPT','certified-vertex-plus-cap',vertex_calls=1,
                              reduced_tau=str(rt),leak_cap_rad=str(upper_rad(cap)))
        # A failed *reduced* allowance is not a rejection.
    if fallback=='none':
        return Hybrid('INCONCLUSIVE','fallback-required',vertex_calls=vr,
                      reduced_tau=str(rt) if rt is not None else None)
    f=direct if fallback=='direct' else v3
    r=f(box,tau)
    return Hybrid('ACCEPT' if r.ok else 'REJECT','exact-'+fallback,r.witness,vr,1,
                  str(rt) if rt is not None else None,
                  str(upper_rad(cap)) if cap.denom_sq is not None else None)
