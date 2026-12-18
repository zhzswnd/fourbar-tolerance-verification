"""Stationary comparison and rational same-phase witnesses on the S15 design set."""
from pathlib import Path
import json,sys,os,time,math
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
from itertools import product
from fractions import Fraction as F
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base.parent/'code'))
from contact import I,states,unit,dot,add,mul,one,two,rot,zero
def dims(r):
    p,h=map(lambda v:tuple(map(F,v)),[r['P'],r['H']])
    bounds=[(i-j,i+j) for i,j in zip(r['mid'],h)]
    assert all(0<l<x<u for (l,u),x in zip(bounds,p))
    assert all(d-a>abs(b-c) and d+a<b+c for d,a,b,c in product(*bounds))
    return p,bounds
def phase(j,t):
    return (I(j*(1-t*t)/(1+t*t)),I(j*2*t/(1+t*t)))
def peak_witness(p,bounds):
    dmax=-1
    for j in [1,-1]:
        t=np.arange(-64,65)/64
        x=j*(1-t*t)/(1+t*t)
        y=j*2*t/(1+t*t)
        def angle(q):
            d,a,b,c=map(float,q)
            v=d-a*x;w=-a*y;n=v*v+w*w
            return np.arctan2(w,v)+np.arccos(np.clip((b*b-n-c*c)/(2*c*np.sqrt(n)),-1,1))
        phi=angle(p)
        for q in product(*bounds):
            err=abs(angle(q)-phi);ix=err.argmax()
            if err[ix]>dmax:
                dmax=err[ix];pick=j,F(int(ix)-64,64),q
    return pick,F(int(math.tan(dmax/2)*10**13)-1,10**13)
def certified(p,bounds,prop=None,depth=6):
    if prop is None:(j,t,v),tau=peak_witness(p,bounds)
    else:
        j,t,v,tau=prop['chart'],F(prop['t']),tuple(map(F,prop['v'])),F(prop['tau'])
    assert j in (1,-1) and abs(t)<=1 and v in product(*bounds) and tau>0
    u=phase(j,t);co,si=I((1-tau*tau)/(1+tau*tau)),I(2*tau/(1+tau*tau))
    assert dot(unit(p,u),unit(v,u)).r<co.l
    D,A,B,C=map(I,p)
    segments=0
    def edge(i,q,l,h,n):
        nonlocal segments
        segments+=1
        q[i]=I(l,h)
        d,a,b,c=q
        for u,e in states(i,d,a,b,c):
            if e[1].r<=0:continue
            w=add(add((d,zero),mul(-a,u)),mul(c,e))
            z=[(D-d,zero),mul(a-A,u),mul(C-c,e)]
            dv=add(add(z[0],z[1]),z[2])
            z[{0:0,1:1,3:2}[i]]=(zero,zero)
            rem=add(add(z[0],z[1]),z[2])
            residual=b*b-B*B+two*dot(w,rem)+dot(dv,dv)
            nominal=add((D,zero),mul(-A,u))
            turn=add(mul(co-one,e),mul(si,rot(e)))
            if (residual+two*C*dot(nominal,turn)).r>0:
                if not n:return False
                mid=(l+h)/2
                return edge(i,q,l,mid,n-1) and edge(i,q,mid,h,n-1)
        return True
    unresolved=[]
    for i in [0,1,3]:
        axes=list(bounds);axes[2]=[bounds[2][1]];axes[i]=[0]
        for k,q in enumerate(product(*axes)):
            if not edge(i,list(map(I,q)),*bounds[i],depth):unresolved.append([i,k])
    return dict(chart=j,t=str(t),v=list(map(str,v)),tau=str(tau),segments=segments,unresolved=unresolved)
def check_local(bounds,w):
    j,t,q=w['chart'],F(w['t']),tuple(map(F,w['q']))
    assert j in (-1,1) and abs(t)<=1 and len(q)==4 and all(a<=i<=b for (a,b),i in zip(bounds,q))
    assert sum(i not in e for i,e in zip(q,bounds))==1
    u=phase(j,t);lo=unit(q,u)[0].l
    assert lo>max(unit(v,u)[0].r for v in product(*bounds))
def diagnostic(p,bounds,m=1024):
    # 4m distinct phases and two repeated chart seams
    t=np.tile(np.arange(-m,m+1)/m,2)
    s=np.repeat([1,-1],2*m+1)
    x=s*(1-t*t)/(1+t*t);y=s*2*t/(1+t*t)
    def angle(q):
        d,a,b,c=map(float,q)
        v=d-a*x;w=-a*y;n=v*v+w*w
        return np.arctan2(w,v)+np.arccos(np.clip((b*b-n-c*c)/(2*c*np.sqrt(n)),-1,1))
    nominal=angle(p);angles=np.array([angle(q) for q in product(*bounds)])
    vl=angles.min(axis=0);vu=angles.max(axis=0);L=vl.copy()
    floats=[list(map(float,k)) for k in bounds]
    b=floats[2][1]
    gap=0;witness=None
    def test(i,q,z,active,phi):
        nonlocal gap,witness
        l,h=floats[i]
        ok=active&(l<z)&(z<h)&(phi>0)&(phi<np.pi)
        better=ok&(phi<L)
        if better.any():L[better]=phi[better]
        ix=int(np.argmax(np.where(ok,vl-phi,0)))
        delta=float(vl[ix]-phi[ix])
        if not ok[ix] or delta<=max(1e-12,gap):return
        exact=[]
        for k,val in enumerate(q):
            if k==i:exact.append(F(int(round(z[ix]*1e8)),10**8))
            else:exact.append(bounds[k][floats[k].index(val)])
        candidate=dict(chart=int(s[ix]),t=str(F(int(round(t[ix]*m)),m)),q=list(map(str,exact)),axis=i)
        check_local(bounds,candidate)
        gap=delta;witness=candidate
    for a,c in product(floats[1],floats[3]):
        ey=(b+a*y)/c
        for sig in (-1,1):
            ex=sig*np.sqrt(np.maximum(0,1-ey**2))
            test(0,[None,a,b,c],a*x-c*ex,abs(ey)<=1,np.arctan2(ey,ex))
    for d,c in product(floats[0],floats[3]):
        for sig,j in product((-1,1),repeat=2):
            perp=(d*y+sig*b)/c
            par=j*np.sqrt(np.maximum(0,1-perp**2))
            test(1,[d,None,b,c],d*x+c*par,abs(perp)<=1,np.arctan2(par*y+perp*x,par*x-perp*y))
    for d,a in product(floats[0],floats[1]):
        z=d-a*(x+1j*y);n=abs(z)**2
        c=np.sqrt(np.maximum(0,n-b*b))
        test(3,[d,a,b,None],c,n>b*b,np.angle((-c+1j*b)*z))
    mv=max(np.max(nominal-vl),np.max(vu-nominal));mp=max(np.max(nominal-L),np.max(vu-nominal))
    return dict(distinct_phases=4*m,approx_local_rad=float(max(vl-L)),local=witness,
        approx_vertex_peak_rad=float(mv),approx_phase_peak_rad=float(mp),approx_peak_gap_rad=float(mp-mv))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    cases=json.loads((base/'sample.json').read_text())
    if '--check' in sys.argv:
        output=list(map(json.loads,(base/'contacts.jsonl').read_text().splitlines()))
        assert len(cases)==len(output)==486
        for r,w in zip(cases,output):
            p,ends=dims(r)
            assert r['id']==w['id'] and certified(p,ends,w['proof'])==w['proof']
            if w['local']:check_local(ends,w['local'])
        print('Checked all recorded comparisons and rational local witnesses')
    else:
        with (base/'contacts.jsonl').open('w') as f:
            for r in cases:
                p,ends=dims(r)
                start=time.perf_counter_ns()
                proof=certified(p,ends)
                elapsed=time.perf_counter_ns()-start
                extra=diagnostic(p,ends)
                print(json.dumps(dict(id=r['id'],proof=proof,contact_ns=elapsed,**extra)),file=f,flush=True)

