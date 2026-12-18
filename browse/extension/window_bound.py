"""Independent rational validation of the complete operating window."""
from window import case,q,l,r,F,product,here
import equality as eq
from equality import P,gate,prove
from collections import Counter
if not __debug__:raise ValueError
D,A,B,C=case['box']['p']
L=P(1,0,1);U=P(1,0,-1);V=P(0,2)
X,Y=D*L-A*U,-A*V
R=(D*D+A*A)*L-2*D*A*U
K=R+(C*C-B*B)*L
eq.H=4*C*C*R*L-K*K
M=2*C*R*L*L
eq.leaves=Counter()
for j,key in [(1,'plus'),(-1,'minus')]:
    tau=F(case[key]);cg=(1-tau*tau)/(1+tau*tau);sg=j*2*tau/(1+tau*tau)
    u,v=cg*X-sg*Y,cg*Y+sg*X
    def residual(point,sign):
        d,a,b,c=point
        g,h=d*L-a*U,-a*V
        f=(d*d+a*a+c*c-b*b)*M-2*d*a*U*(2*C*R*L)-2*c*K*(g*u+h*v)
        return gate(sign*f,sign*2*c*(-g*v+h*u))
    for p in product(*zip(case['box']['l'],case['box']['u'])):
        prove([residual(p,j)],l,r)
    if j<0:
        # Prove negative strict residual and positive trial sine on a subinterval.
        # Scale the common numerator by adding one before exclusion.
        f,g,_=residual(q,1)
        for test in [gate(f+1,g),gate(K*v+1,-u)]:
            prove([test],F(-2127,5000),r)
print('32 vertex signs and strict edge subwindow verified',eq.leaves)

