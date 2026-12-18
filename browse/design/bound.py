"""Outward rational lower bound for continuous reciprocal-index minimization.
Uses only Python standard-library rational arithmetic and integer square roots
for the lower bound. Pass --full for a separate sextic upper-bound check.
"""
import sys,json,math
from fractions import Fraction as Q
from pathlib import Path
from dataclasses import asdict
out=Path(__file__).resolve().parent
if not __debug__:raise RuntimeError('Enable assertions')
class I:
    """Rational closed intervals. Direct endpoints preserve all dependencies conservatively."""
    def __init__(self,a,b=None):
        self.l=Q(a)
        self.u=self.l if b is None else Q(b)
        assert self.l<=self.u
    def __add__(self,y):
        z=interval(y)
        return I(self.l+z.l,self.u+z.u)
    __radd__=__add__
    def __neg__(self):return I(-self.u,-self.l)
    def __sub__(self,y):return self+(-interval(y))
    def __rsub__(self,y):return (-self)+y
    def __mul__(self,y):
        z=interval(y)
        ps=[a*b for a in (self.l,self.u) for b in (z.l,z.u)]
        return I(min(ps),max(ps))
    __rmul__=__mul__
    def __truediv__(self,y):
        z=interval(y)
        assert z.l>0
        return self*I(1/z.u,1/z.l)
    def sqrt(self):
        assert self.l>0
        s=10**40
        return I(Q(math.isqrt(int(self.l*s*s)),s),Q(math.isqrt(int(self.u*s*s))+1,s))
    def record(self):
        s=10**22
        return [str(Q(math.floor(self.l*s),s)),str(Q(math.ceil(self.u*s),s))]
def interval(x):return x if isinstance(x,I) else I(x)
P=tuple(map(Q,['254','108','279.4','270.5']))
H=tuple(map(Q,['.5','.3','.5','.5']))
p=tuple(map(Q,['.365407395743','.3','.279686022066','.306917841781']))
lam=Q('12.78375609')
t=Q('.208974627')
tau=Q(1,300)
def bound():
    D,A,B,C=P
    d,a,b,c=p
    assert all(Q('.02')<=x<=y for x,y in zip(p,H))
    assert D-H[0]-A-H[1]>abs(B-C)+H[2]+H[3] and D+H[0]+A+H[1]<B-H[2]+C-H[3]
    x,y=(1-t*t)/(1+t*t),2*t/(1+t*t)
    zx,zy=D-A*x,-A*y
    R=zx*zx+zy*zy
    k=(B*B-R-C*C)/(2*C)
    z=I(R-k*k).sqrt()
    ex0,ey0=(k*zx-z*zy)/R,(k*zy+z*zx)/R
    assert ey0.l>0
    cg,sg=(1-tau*tau)/(1+tau*tau),2*tau/(1+tau*tau)
    ex,ey=cg*ex0+sg*ey0,cg*ey0-sg*ex0
    assert ey.l>Q('.9993')
    wx,wy=(D-d)-(A+a)*x+(C-c)*ex,-(A+a)*y+(C-c)*ey
    r=(wx*wx+wy*wy).sqrt()
    gap=r-B-b
    alpha=[wx/r,(x*wx+y*wy)/r,I(1),(ex*wx+ey*wy)/r]
    b1=[lam*ai-1/pi**2 for ai,pi in zip(alpha,p)]
    # Subtracting 3 lambda/(2r) for b as well is a conservative simplification.
    q=[1/(pi*pi*hi)-I(3*lam)/(2*r) for pi,hi in zip(p,H)]
    assert all(v.l>14 for v in q)
    assert 0<gap.l<=gap.u<Q('2.055e-12')
    assert all(max(abs(f.l),abs(f.u))<Q('2e-9') for i,f in enumerate(b1) if i!=1)
    assert b1[1].u<0 and a==H[1]
    penalty=sum(max(abs(f.l),abs(f.u))**2/(4*g.l) for i,(f,g) in enumerate(zip(b1,q)) if i!=1)
    J=sum(1/v for v in p)
    lower=J-lam*gap.u-penalty
    assert Q('12.90364364330')<lower<J<Q('12.90364364334')
    s=10**16
    return dict(p=p,t=t,lam=lam,trial_sine=ey.record(),r=r.record(),gap=gap.record(),
                alpha=[u.record() for u in alpha],linear=[u.record() for u in b1],quadratic=[u.record() for u in q],
                penalty_upper=Q(math.ceil(penalty*10**22),10**22),
                lower=Q(math.floor(lower*s),s),candidate=J,total=sum(p))
if __name__=='__main__':
    result=bound()
    if '--full' in sys.argv:
        sys.path.insert(0,str(out.parent/'code'))
        from sextic import Box,direct6
        r=direct6(Box.from_lists(P,p),tau)
        assert r.ok and r.charts_checked==56 and r.max_degree<=6
        result['upper_check']=asdict(r)
    print(json.dumps(result,indent=2,default=str))


