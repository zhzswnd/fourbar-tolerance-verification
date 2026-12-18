"""Fixed-phase, directional separation on the Akhadkar 0.040 mm box.
The sign is evaluated using only rational arithmetic, including the radical."""
from fractions import Fraction as F
from itertools import product
import json
def sign(a):return int(a>0)-int(a<0)
def radical(f,g,h):
    assert h>0
    if f*g>=0:return sign(f) or sign(g)
    return sign(f)*sign(f*f-h*g*g)
def check():
    P=list(map(F,['254','108','279.4','270.5']))
    H=list(map(F,['.5','.3','.04','.5']))
    D,A,B,C=P
    t=F(-17,40);tau=F(703,400000)
    x=(1-t*t)/(1+t*t);y=2*t/(1+t*t)
    co=(1-tau*tau)/(1+tau*tau);si=2*tau/(1+tau*tau)
    X=D-A*x;Y=-A*y;n=X*X+Y*Y;k=(B*B-C*C-n)/(2*C);disc=n-k*k
    # Rotated vector v, then trial e=(kv+sqrt(disc) Jv)/n.
    m=co*X+si*Y;w=-si*X+co*Y
    assert radical(k*w,m,disc)>0
    def residual(q):
        d,a,b,c=q
        u=d-a*x;v=-a*y
        return radical(n*(u*u+v*v+c*c-b*b)+2*c*k*(u*m+v*w),2*c*(-u*w+v*m),disc)
    verts=list(product(*[(v-h,v+h) for v,h in zip(P,H)]))
    edge=(D,A-H[1],B+H[2],C-H[3])
    assert all(d-a>abs(b-c) and d+a<b+c for d,a,b,c in verts)
    data=dict(t=t,tau=tau,q=edge,vertex_signs=list(map(residual,verts)),edge_sign=residual(edge))
    assert set(data['vertex_signs'])=={1} and data['edge_sign']==-1
    return data
if __name__=='__main__':
    if not __debug__:raise ValueError('enable assertions')
    print(json.dumps(check(),default=str,indent=2))

