"""Check the D6 generator against direct Euclidean geometry over Q[s]/(s*s-H).
SymPy is used by the target under test only. All scalar checks use fractions.
"""
from fractions import Fraction as Q
from pathlib import Path
from itertools import product
import sys,json,math
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'code'))
from sextic import Sextic,t,one,PL,Box,items
def add(x,y):return x[0]+y[0],x[1]+y[1]
def scale(x,k):return x[0]*k,x[1]*k
def times(x,y,H):return x[0]*y[0]+x[1]*y[1]*H,x[0]*y[1]+x[1]*y[0]
def cn(x):return Q(x),Q(0)
def plus(a,b):return tuple(add(x,y) for x,y in zip(a,b))
def mult(k,a):return tuple(scale(x,k) for x in a)
def J(a):return (scale(a[1],-1),a[0])
def dot(x,y,H):return add(times(x[0],y[0],H),times(x[1],y[1],H))
def model(P,side,chart,tau,z):
    D,A,B,C=P
    L=1+z*z
    x,y=Q(chart*(1-z*z),L),Q(2*chart*z,L)
    a,b=D-A*x,-A*y
    r=a*a+b*b
    k=(B*B-C*C-r)/(2*C)
    H=(r-k*k)*(2*C*L)**2
    assert H>0 and H.denominator==1
    e=((a*k/r,-b/(2*C*L*r)),(b*k/r,a/(2*C*L*r)))
    co=(1-tau*tau)/(1+tau*tau)
    si=2*side*tau/(1+tau*tau)
    e=plus(mult(co,e),mult(si,J(e)))
    axes=((cn(1),cn(0)),(cn(-x),cn(-y)),e)
    den=(tau.numerator**2+tau.denominator**2)*2*C*r*L*L
    assert dot(e,e,H)==cn(1) and den>0
    return axes,den,H,r*L

def raw(axes,H,side,ends):
    lengths=ends[0],ends[1],ends[3]
    b=ends[2][int(side<0)]
    for d,a,c in product(*lengths):
        w=plus(plus(mult(d,axes[0]),mult(a,axes[1])),mult(c,axes[2]))
        yield 'vertex',(d,a,b,c),(axes[2][1],scale(add(dot(w,w,H),cn(-b*b)),side))
    if side==1:return
    for j,(lo,hi) in enumerate(lengths):
        k,l=[i for i in range(3) if i!=j]
        for m,n in product(lengths[k],lengths[l]):
            w=plus(mult(m,axes[k]),mult(n,axes[l]))
            foot=scale(dot(w,axes[j],H),-1)
            perp=dot(w,J(axes[j]),H)
            if j==1:perp=scale(perp,-1)
            yield ('ground','crank','rocker')[j],(m,n),(axes[2][1],add(foot,cn(-lo)),
                   add(cn(hi),scale(foot,-1)),add(cn(b),perp),add(cn(b),scale(perp,-1)))
def test(c):
    p,h=[list(map(Q,c[k])) for k in ('P','H')]
    tau=Q(c['tau'])
    m=math.lcm(*(x.denominator for x in p+h))
    P=tuple(int(m*v) for v in p)
    ends=tuple((int(m*(x-y)),int(m*(x+y))) for x,y in zip(p,h))
    box=Box(P,tuple(int(m*y) for y in h),ends)
    count=0
    for side,chart in product([1,-1],repeat=2):
        obj=Sextic(P,tau,chart*(one-t*t),2*chart*t,PL,side)
        seen=list(items(box,obj,side,True))
        pol=[]
        for kind,q,tests in seen:
            for f,g in tests:
                h=(f*f-obj.H*g*g).exquo(obj.R)
                assert f.degree()<=4 and g.degree()<=2 and h.degree()<=6
                pol.append((f,g,h))
        for z in range(-3,4):
            axes,den,H,R=model(P,side,chart,tau,z)
            assert H==int(obj.H.eval(z)) and R==int(obj.R.eval(z)) and den==int(obj.D.eval(z))
            actual=list(raw(axes,H,side,ends))
            assert [(k,q,len(v)) for k,q,v in actual]==[(k,q,len(v)) for k,q,v in seen]
            for (f,g,h),pair in zip(pol,[x for _,_,seq in actual for x in seq]):
                F,G=scale(pair,den)
                assert (F,G)==(int(f.eval(z)),int(g.eval(z)))
                assert F*F-H*G*G==R*int(h.eval(z))
                count+=1
    return count
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    cases=json.loads((root/'methods/inputs.json').read_text())
    count=sum(test(c) for c in cases)
    assert count==8*2*(16*2+12*5)*7
    print('D6 direct pair and quotient checks:',count)
