"""Independent of symbolic coefficient generation. Exact rational tests in mm."""
import sys,json,math
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from window_disk import I,one,two,rot,unit,dot,S,outer,tangent_bounds
def sweep(A,H,N=1024):
    # d = D+{75,80,85}, nominal ground D+75.25
    D=A-20
    assert H<=Q('.004364')
    if A==65:
        # local branch, x = d - a cos(theta); |y| <= 2 H a
        assert H==Q('.001')
        assert 120-Q('65.005')+Q('99.995')>Q('80.010')
        assert 120-Q('65.005')-Q('100.005')>-46
        assert 130-Q('64.995')*(1-2*H**2)-Q('99.995')<0
        assert (2*H*Q('65.005'))<Q('.131') and 46**2+Q('.131')**2<Q('79.990')**2
        assert Q('120.25')+65>80+100
    else:
        assert A==20 and H>tangent_bounds('0.5',60)[1]
    # The radial envelope has a= A, c=100, effective b within 0.020 of 80.
    assert 55>Q('20.02') and 65+2*A*H**2<66
    assert 46**2+1<Q('79.98')**2 and 2*H*A<1
    out={i:[] for i in [75,80,85]}
    for j in range(N):
        t=I(H*(2*j-N)/N,H*(2*j+2-N)/N)
        u=((one-t*t)/(one+t*t),two*t/(one+t*t))
        ref=unit([D+Q('75.25'),A,80,100],u)
        for i in out:
            for B in [Q('79.98'),Q('80.02')]:
                e=unit([D+i,A,B,100],u)
                assert dot(e,ref).l>0
                out[i].append(dot(rot(ref),e))
    for i,v in out.items():
        lo,hi=outer(I.raw(min(x.l for x in v),max(x.r for x in v)))
        print('a,d',A,D+i,'mdeg',lo,hi)
        if i==80:assert hi<=-110
        else:assert lo>=-100 and hi<=100

def slack():
    t=Q('-0.4249');tau=Q(703,400000)
    u=I((1-t*t)/(1+t*t)),I(2*t/(1+t*t))
    x,y=unit([254,108,Q('279.4'),Q('270.5')],u)
    co,si=I((1-tau*tau)/(1+tau*tau)),I(2*tau/(1+tau*tau))
    ex,ey=x*co+y*si,y*co-x*si
    assert ey.l>0
    w=I(Q('254.5'))-I(Q('107.7'))*u[0]+I(270)*ex,I(270)*ey-I(Q('107.7'))*u[1]
    v=(dot(w,w).sqrt()-I(Q('279.44')))*I(1000)
    assert Q('.20386747')<Q(v.l,S)<=Q(v.r,S)<Q('.20386748')
    print('radial slack um',float(Q(v.l,S)))

def screen():
    cases=json.loads((Path(__file__).resolve().parents[1]/'survey/sample.json').read_text())
    for part in [True,False]:
        group=[r for r in cases if not part or r['subset']]
        limits=[]
        for r in group:
            h=list(map(Q,r['H']))
            ends=[(i-j,i+j) for i,j in zip(r['mid'],h)]
            b=ends[2][1]
            vals=[]
            for j in (0,1,3):
                eta=h[j]**2
                for d,a,c in product(ends[0],ends[1],ends[3]):
                    if d==ends[0][1] and c==ends[3][1]:continue
                    if j==0 and c!=ends[3][0] or j==3 and d!=ends[0][0]:continue
                    m=min(4*p*c*c-(w-p-c*c)**2 for p,w in product(((d-a)**2,(d+a)**2),(b*b,b*b+eta)))
                    assert m>0
                    vals.append(eta**2/m)
            limits.append(max(vals))
        below=sum(t<Q(174,10**6)**2 for t in limits)
        assert (len(group),below)==((91,91) if part else (486,434))
        if part:assert max(limits)<Q(166,10**6)**2
        print('n, max upper (urad), below 174 urad',len(group),1e6*math.sqrt(max(limits)),sum(t<Q(174,10**6)**2 for t in limits))
if __name__=='__main__':
    if not __debug__: raise ValueError
    slack()
    sweep(20,Q('.004364'))
    sweep(65,Q('.001'))
    screen()

