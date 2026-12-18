"""A stronger case-check: interval arithmetic over the entire 4-D box, no edge theorem."""
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import argparse
from collections import Counter
from copy import deepcopy
import json

from interval_support import (B,I,D,C,O,EX,rat,unit,rocker,add,mul,j,dot,norm2,
                    regular,bounds,complete,load_cases,S1,tau_pair,require)


class Direct:
    def __init__(self,case):
        self.p,self.h=tuple(map(F,case['P'])),tuple(map(F,case['H']))
        self.margins=regular(self.p,self.h)
        self.box=tuple((x-h,x+h) for x,h in zip(self.p,self.h))
        self.cs,self.sn=tau_pair(F(case['tau']))
        require(self.cs*self.cs+self.sn*self.sn==1 and self.sn>0,'invalid trial angle')

    @lru_cache(maxsize=2048)
    def phase(self,chart,l,h):
        t=D(I(rat(l).l,rat(h).h),O)
        u=unit(chart,t)
        e,r=rocker(self.p,u)
        return u,e,add(r,mul(C(self.p[3]),e))

    def play(self,chart,l,h,sign):
        u,e,w=self.phase(chart,l,h)
        k=add(mul(C(self.cs-1),e),mul(C(sign*self.sn),j(e)))
        return u,e,w,add(e,k),k

    @staticmethod
    def real(v):
        return D(I(rat(v[0]).l,rat(v[1]).h))

    def w_offset(self,phase,box):
        u,e,w,v,k=phase
        dd,da,db,dc=(self.real((j-i,k-i)) for i,(j,k) in zip(self.p,box))
        c=self.real(box[3]); b=self.real(box[2])
        dw=add(add(mul(dd,EX),mul(-da,u)),add(mul(dc,e),mul(c,k)))
        return dw,db,b

    def bad(self,phase,chosen,sign):
        u,e,w,v,k=phase
        dw,db,b=self.w_offset(phase,chosen)
        return C(sign)*(C(2)*dot(w,dw)+norm2(dw)-db*(b+C(self.p[2])))

    def prove(self,sign,chart,lo,hi):
        try:
            phase=self.play(chart,lo,hi,sign)
        except ArithmeticError:
            return None
        u,e,w,v,k=phase
        if v[1].v.h<=0:
            return ['inactive',str(v[1].v.h)]
        dw,db,b=self.w_offset(phase,self.box)
        ww=add(w,dw)
        grads=(C(2*sign)*ww[0],C(-2*sign)*dot(ww,u),C(-2*sign)*b,C(2*sign)*dot(ww,v))
        selection=['R' if g.v.l>=0 else 'L' if g.v.h<=0 else 'B' for g in grads]
        # Each coordinate is fixed only under one sign throughout the original box.
        vals=tuple((x,x) if s=='L' else (y,y) if s=='R' else (x,y)
                   for s,(x,y) in zip(selection,self.box))
        en=self.bad(phase,vals,sign)
        if en.v.h<=0:
            return ['natural',''.join(selection),str(en.v.h)]
        m=(lo+hi)/2
        em=self.bad(self.play(chart,m,m,sign),vals,sign)
        dx=I(rat(lo-m).l,rat(hi-m).h)
        rng=en.v.intersect(em.v+dx*en.d)
        if rng.h<=0:
            return ['mean',''.join(selection),str(rng.h)]
        # Exact expansion about the spatial center of all remaining free dimensions.
        # For the bad quantity +/-F, the positive square contributes at most
        # (sum half-widths)^2 in the upper sign, and at most zero in the lower.
        mids=tuple(((a+b)/2,)*2 for a,b in vals)
        widths=tuple((b-a)/2 for a,b in vals)
        require(widths[2]==0,'expected strictly monotone coupler length')
        en0=self.bad(phase,mids,sign)
        em0=self.bad(self.play(chart,m,m,sign),mids,sign)
        en0=en0.v.intersect(em0.v+dx*en0.d)
        dw0,_,_=self.w_offset(phase,mids)
        w0=add(w,dw0)
        extra=rat(sum(widths)**2 if sign==1 else 0).h
        for half,uv in zip((widths[0],widths[1],widths[3]),(EX,u,v)):
            slope=dot(w0,uv).v
            extra+=(rat(2*half)*I(0,max(abs(slope.l),abs(slope.h)))).h
        if en0.h+extra<=0:
            return ['spatial-expansion',''.join(selection),str(en0.h+extra)]
        return None

    def generate(self):
        records=[]; unknown=[]; attempted=0
        for sign in (1,-1):
            for chart in (0,1):
                todo=['']
                while todo:
                    p=todo.pop()
                    v=self.prove(sign,chart,*bounds(p)) if attempted<100000 else None
                    attempted+=1
                    if v is not None:
                        records.append([sign,chart,p,v])
                    elif len(p)>=24 or attempted>=100000:
                        unknown.append([sign,chart,p])
                    else:
                        todo.extend((p+'1',p+'0'))
        return {'state':'UNKNOWN' if unknown else 'PASS','closed_cells':records,
                'unresolved':unknown,'attempted':attempted,'strict_margins':self.margins}

    def replay(self,result):
        require(result['state']=='PASS' and not result['unresolved'] and
                result['case']==S1,'no complete primary proof to replay')
        groups={(s,j):[] for s in (1,-1) for j in (0,1)}
        for sign,chart,p,v in result['closed_cells']:
            require((sign,chart) in groups and len(p)<=24,'invalid signed chart or path')
            groups[sign,chart].append(p)
            require(self.prove(sign,chart,*bounds(p))==v,'invalid spatial-phase cell')
        for paths in groups.values(): complete(paths)
        return len(groups),len(result['closed_cells'])


def main():
    p=argparse.ArgumentParser()
    p.add_argument('action',choices=('generate','replay','controls'))
    p.add_argument('benchmark',type=Path)
    p.add_argument('proof',type=Path)
    a=p.parse_args()
    g=Direct(load_cases(a.benchmark)[S1])
    if a.action=='generate':
        out=g.generate(); out['case']=S1
        a.proof.write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
        print(S1,out['state'],len(out['closed_cells']),len(out['unresolved']),out['attempted'])
        if out['unresolved']: print('first unresolved',out['unresolved'][0])
    elif a.action=='replay':
        out=json.loads(a.proof.read_text(encoding='utf8'))
        print(S1,'direct full-box PASS',g.replay(out))
    else:
        out=json.loads(a.proof.read_text(encoding='utf8'))
        groups, cells=g.replay(out)
        print(S1,'direct full-box PASS',groups,cells)
        print('modes',dict(Counter(row[3][0] for row in out['closed_cells'])))
        print('max depth',max(len(row[2]) for row in out['closed_cells']))
        for change,expected in (('remove-cell','gap in required closed chart cover'),
                                ('alter-bound','invalid spatial-phase cell')):
            m=deepcopy(out)
            if change=='remove-cell': m['closed_cells'].pop()
            else: m['closed_cells'][0][3][-1]=str(int(m['closed_cells'][0][3][-1])+1)
            try:
                g.replay(m)
            except ValueError as e:
                require(str(e)==expected,'mutation failed for unexpected reason')
                print(change,str(e))
            else:
                raise ValueError('bad direct full-box certificate accepted')


if __name__=='__main__':main()
