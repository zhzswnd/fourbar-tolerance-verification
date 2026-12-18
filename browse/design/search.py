"""Exploratory KKT initialization, not needed for any certificate."""
from mpmath import mp
mp.dps=45
m=mp.mpf
D,A,B,C=map(m,['254','108','279.4','270.5'])
def states(d,a,b,c,t):
    u=(1+mp.j*t)/(1-mp.j*t)
    z=D-A*u
    phi=mp.arg(z)+mp.acos((B**2-abs(z)**2-C**2)/(2*C*abs(z)))-2*mp.atan(1/m(300))
    e=mp.exp(mp.j*phi)
    W=z+C*e-(d+a*u+c*e)
    r=abs(W)
    alpha=[mp.re(v*mp.conj(W))/r for v in (1,u,e)]
    return r-B-b,*alpha
def eqs(d,a,b,c,t,cap):
    g,h,j,k=states(d,a,b,c,t)
    return g,h-b**2/d**2,j-b**2/a**2 if not cap else a-m('.3'),k-b**2/c**2,mp.diff(lambda T:states(d,a,b,c,T)[0],t)
for cap in [True,False]:
    q=mp.findroot(lambda d,a,b,c,t:eqs(d,a,b,c,t,cap),[.36,.3,.28,.31,.21])
    d,a,b,c,t=q
    print('solution',q, 'lambda',1/b**2,'a residual',states(*q)[2]/b**2-1/a**2)
    print('total',sum(q)-t,'cost',sum(1/i for i in (d,a,b,c)))

