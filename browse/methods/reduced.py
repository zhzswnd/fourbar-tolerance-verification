"""128-fractional-bit outward enclosures after the vertex/edge reduction.
Inherits the former whole-box traversal, dyadic arithmetic, nominal-direction
routine and vertex probes. Caches are cleared between runs by benchmark.py.
"""
from pathlib import Path
from fractions import Fraction as F
from itertools import product
import sys
BASE=Path(__file__).resolve().parent
sys.path.insert(0,str(BASE/'original'))
from compare_worker import WholeBox,strict_case
from full_box import Direct
from interval_support import C,I,B,EX,add,mul,dot,norm2,rat,bounds,complete

def cache_reset():
    Direct.phase.cache_clear()
    C.cache_clear()

class Reduced(Direct):
    def __init__(self,case):
        super().__init__(case)
        self.rows={1:[], -1:[]}
        for s in (1,-1):
            limits=[self.box[i] for i in (0,1,3)]
            b=self.box[2][0 if s==1 else 1]
            for z in product(*[range(2) if v[0]<v[1] else range(1) for v in limits]):
                d,a,c=[v[h] for h,v in zip(z,limits)]
                lengths=(d,a,b,c)
                diffs=[C(v-v0) for v,v0 in zip(lengths,self.p)]
                incident=[]
                # Each lower edge is considered only at its left endpoint.
                if s<0:
                    incident=[(i,C(y-x)) for i,(x,y) in enumerate(limits) if z[i]==0 and y>x]
                self.rows[s].append((lengths,diffs,C(c),C(b+self.p[2]),incident))

    def terms(self,phase,s):
        u,e,w,v,k=phase
        axes=(EX,(-u[0],-u[1]),v)
        for lengths,(dd,da,db,dc),c,bsum,incident in self.rows[s]:
            dw=add(add(mul(dd,EX),mul(-da,u)),add(mul(dc,e),mul(c,k)))
            F0=C(2)*dot(w,dw)+norm2(dw)-db*bsum
            yield lengths,'vertex',C(s)*F0,()
            if incident:
                ww=add(w,dw)
                for i,width in incident:
                    # F(l+y)=F(l)+2*g*y+y^2, 0<=y<=width.
                    # Project only if g<0 and g+width>0.
                    g=dot(ww,axes[i])
                    yield lengths,('ground','crank','rocker')[i],g.sq()-F0,(-g,g+width)

    def prove(self,sign,chart,lo,hi):
        phase=self.play(chart,lo,hi,sign)
        if phase[3][1].v.h<=0:return ['inactive']
        mid=(lo+hi)/2
        dx=I(rat(lo-mid).l,rat(hi-mid).h)
        ref=None
        for i,(_,_,bad,gates) in enumerate(self.terms(phase,sign)):
            if bad.v.h<=0 or any(g.v.h<=0 for g in gates):continue
            if ref is None:ref=list(self.terms(self.play(chart,mid,mid,sign),sign))
            m,gs=ref[i][2:]
            if (m.v+dx*bad.d).h<=0:continue
            if any((v.v+dx*g.d).h<=0 for g,v in zip(gates,gs)):continue
            return None
        return ['reduced']

class Projected(WholeBox):
    def __init__(self,engine,case,opt):
        _,h=strict_case(case)
        import interval_support
        self.d,self.ar,self.opt,self.case=Reduced(case),interval_support,opt,case
        if B!=1<<opt['interval_bits']:raise ValueError('precision mismatch')
        self.vertices=tuple(product(*(e if h0 else e[:1] for e,h0 in zip(self.d.box,h))))
        self.checked=set()
    def edge(self,chart,t):
        phase=self.d.play(chart,t,t,-1)
        if phase[3][1].v.l<=0:return
        for q,name,bad,gates in self.d.terms(phase,-1):
            if gates and bad.v.l>0 and all(g.v.l>0 for g in gates):
                return dict(chart=chart,t=str(t),left=list(map(str,q)),edge=name,
                    shift_lower=str(F(gates[0].v.l,B)),shift_upper=str(F(gates[0].v.h,B)),
                    signed_lower=str(F(bad.v.l,B)))
    def at(self,chart,t):
        if (chart,t) in self.checked:return
        w=super().at(chart,t)
        if w is not None:return w
        try:return self.edge(chart,t)
        except ArithmeticError:return None
    def replay(self,out):
        if out['status']=='REJECT' and 'edge' in out['witness']:
            w=out['witness']
            if w['chart'] not in (0,1) or abs(F(w['t']))>1 or self.edge(w['chart'],F(w['t']))!=w:
                raise ValueError('projected point challenge failed')
            return dict(status='REJECT',verified=1)
        return super().replay(out)

# Both interval searches reuse the same signed closed-cell binary traversal.
def instance(method,case,opt):
    return {'whole':WholeBox,'reduced':Projected}[method](BASE/'original',case,opt)
