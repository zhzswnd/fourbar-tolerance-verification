"""Geng et al. (2016), doi 10.1016/j.mechmachtheory.2016.05.013.
Pointwise angular spans and the open crank-contact interval in Section S22.
All decisions use outward bounds. The only floating-point step is a proposal.
"""
from fractions import Fraction as Q
from math import asin, degrees, floor
from window_disk import I,S,dot,rot,unit,tangent_bounds,one,two
from contact import zero,mul,add

# Fig. 3 and Tables 1 and 2. Common length unit as printed.
q0=tuple(map(Q,('100','57.95','121.47','109.78')))
w=r=Q('0.02')
h=(w,w,w+4*r,w)
L=tuple(x-y for x,y in zip(q0,h))
U=tuple(x+y for x,y in zip(q0,h))
box=tuple(I(x,y) for x,y in zip(L,U))
# Spans of the displayed 'Proposed method' columns of Table 4 in 0.0001 deg.
displayed=(1470,1376,1346,1341,1342,1346,1352,1359,1366,1373)
scale=10**10
def direction(x):
    if x==0:return one,zero
    t=I(*tangent_bounds(abs(x),90))
    if x<0:t=-t
    return (one-t*t)/(one+t*t),two*t/(one+t*t)
def arc(s):
    assert -S<s.l<=s.r<S
    n=floor(degrees(asin(s.l/S))*scale)
    j=n+1
    while direction(Q(n,scale))[1].r>=s.l:n-=1
    while direction(Q(j,scale))[1].l<=s.r:j+=1
    assert -90*scale<n<j<90*scale and j-n<=2
    return n,j
def diff(a,b):
    assert dot(a,b).l>0
    return arc(dot(rot(a),b))
def ends(u):
    # Uniform signs of d phi/d(d,a,b,c) from Section 2.2 over the box.
    d,a,b,c=box
    z=add((d,zero),mul(-a,u))
    n=dot(z,z)
    k=(b*b-n-c*c)/(two*c)
    assert (n-k*k).l>0
    e=add(mul(k/n,z),mul((n-k*k).sqrt()/n,rot(z)))
    assert e[1].l>0
    W=add(z,mul(c,e))
    der=(W[0],-dot(W,u),-b,dot(W,e))
    assert all(i.l>0 or i.r<0 for i in der)
    m=tuple(x if i.l>0 else y for x,y,i in zip(L,U,der))
    M=tuple(y if i.l>0 else x for x,y,i in zip(L,U,der))
    return unit(m,u),unit(M,u)
def contact(a):
    # q=(d_min, a, b_eff_max, c_min), W=-b J u.  Parameter a may be an interval.
    d,b,c=map(I,(L[0],U[2],L[3]))
    n=a*a+b*b
    k=(n+d*d-c*c)/(two*d)
    assert (n-k*k).l>0
    v=(n-k*k).sqrt()
    u=((a*k-b*v)/n,(b*k+a*v)/n)
    e=mul(one/c,add(add(mul(a,u),mul(-b,rot(u))),(-d,zero)))
    assert u[0].r<0<u[1].l and e[1].l>0
    # dtheta/da has negative denominator and positive numerator.
    assert (b*u[0]-a*u[1]).r<0<(a/d-u[0]).l
    # d and c give minima at their lower endpoints for all possible lengths.
    D,A,B,C=box
    assert (D-A*u[0]-C).l>0
    assert (B*B+C*C-D*D-A*A+two*D*A*u[0]).l>0
    return u,e
def decimal(k):
    return f"{k//scale}.{k%scale:010d}"
def interval(p):return ' '.join(map(decimal,p))
def verify():
    assert min(L)>0 and L[0]-U[1]>max(U[2]-L[3],U[3]-L[2]) and L[2]+L[3]>U[0]+U[1]
    print("input_deg span_lo_deg span_hi_deg absolute_display_gap_lo_deg absolute_display_gap_hi_deg")
    gaps=[]
    for i,wid in enumerate(displayed):
        x=Q(1051+100*i,10)
        u=tuple(-t for t in direction(x-180))
        v=diff(*ends(u))
        t=wid*(scale//10000)
        g=(max(0,v[0]-t,t-v[1]),max(v[1]-t,t-v[0]))
        print(f"{x.numerator//10}.1",interval(v),interval(g))
        gaps.append(g)
    assert max(g[1] for g in gaps)<scale//10000
    print("largest absolute gap (deg)",interval(tuple(map(max,zip(*gaps)))))
    contact(box[1])
    theta=[]
    for a in (U[1],q0[1],L[1]):
        u,e=contact(I(a))
        v=tuple(90*scale+i for i in arc(-u[0]))
        theta.append(v)
        print('crank',a,'phase (deg)',interval(v))
        if a==q0[1]:
            ds=[diff(e,unit((L[0],z,U[2],L[3]),u)) for z in (L[1],U[1])]
            print('vertex gap (deg)',interval(tuple(map(min,zip(*ds)))))
            assert all(x>0 for x,y in ds)
    assert Q(1151,10)*scale<theta[0][0]<theta[0][1]<theta[1][0]<theta[1][1]<theta[2][0]<theta[2][1]<Q(1251,10)*scale
    print('interval length (deg)',interval((theta[2][0]-theta[0][1],theta[2][1]-theta[0][0])))
if __name__=='__main__':
    if not __debug__:raise ValueError("enable assertions")
    verify()
