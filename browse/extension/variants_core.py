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
def certified(p,bounds,prop=None,depth=6,mode=0):
    if prop is None:(j,t,v),tau=peak_witness(p,bounds)
    else:
        j,t,v,tau=prop['chart'],F(prop['t']),tuple(map(F,prop['v'])),F(prop['tau'])
    assert j in (1,-1) and abs(t)<=1 and v in product(*bounds) and tau>0
    u=phase(j,t);co,si=I((1-tau*tau)/(1+tau*tau)),I(2*tau/(1+tau*tau))
    assert dot(unit(p,u),unit(v,u)).r<co.l
    D,A,B,C=map(I,p)
    segments=auto=0
    def edge(i,q,l,h,n):
        nonlocal segments,auto
        segments+=1
        q[i]=I(l,h)
        d,a,b,c=q
        for u,e in states(i,d,a,b,c):
            if e[1].r<=0:continue
            if mode==2 and (co*e[1]+si*e[0]).r<=0:
                auto+=1;continue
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
            if mode and ((i==0 and q[3]==bounds[3][1]) or (i==3 and q[0]==bounds[0][1]) or (i==1 and q[0]==bounds[0][1] and q[3]==bounds[3][1])):continue
            if not edge(i,list(map(I,q)),*bounds[i],depth):unresolved.append([i,k])
    return dict(chart=j,t=str(t),v=list(map(str,v)),tau=str(tau),segments=segments,auto=auto,unresolved=unresolved)

