"""Exact threshold tests with sextic phase polynomials.
Use Python >=3.9, SymPy 1.14.0.
Uses the V8 input, candidate enumeration and V3 sign cell interfaces.
"""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent/'scripts'))
from check4r import Box, Q, Result, Signs, one, t, PL, ck, items, Residual

class Sextic(Residual):
    def __init__(self,ref,tau,X,Y,L,j):
        D,A,B,C=ref
        R=(D*D+A*A)*L-2*D*A*X
        K=R+(C*C-B*B)*L
        self.H=4*C*C*R*L-K*K
        self.R=R
        n,k=tau.numerator,tau.denominator
        cs,ss=k*k-n*n,2*j*k*n
        ed=2*(k*k+n*n)*C*R
        self.D=ed*L
        self.ux=X*ed
        self.uy=Y*ed
        z1=D*L-A*X
        z2=-A*Y
        p=D*X-A*L
        q=D*Y
        # dot products against Z and JZ after rotation onto the coefficient.
        self.ex=(-K*(cs*z1-ss*z2), -cs*z2-ss*z1)
        self.ey=(-K*(ss*z1+cs*z2), -ss*z2+cs*z1)
        self.u_e=(-K*(cs*p+ss*q), cs*q-ss*p)
        self.ju_e=(-K*(-cs*q+ss*p), cs*p+ss*q)

def direct6(box,tau,edges=True):
    ck(theta=tau)
    count=cells=degree=0
    for chart in (1,-1):
        X,Y=chart*(one-t*t),2*chart*t
        for side in (1,-1):
            res=Sextic(box.ref,tau,X,Y,PL,side)
            for kind,q,tests in items(box,res,side,edges):
                control=Signs()
                cond=[]
                for f,g in tests:
                    h=(f*f-g*g*res.H).exquo(res.R)
                    if f.degree()>4 or g.degree()>2 or h.degree()>6:
                        raise ArithmeticError('degree certificate')
                    cond.append(control.radical(control.base(f),control.base(g),
                                                control.base(res.H),control.base(h)))
                count+=1
                degree=max(degree,max(p.degree() for p in control.index))
                for signs,phase in control.cells():
                    cells+=1
                    if all(v(signs)>0 for v in cond):
                        return Result(False,(chart,side,kind,q,phase),count,cells,degree)
    return Result(True,None,count,cells,degree)


