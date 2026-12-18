"""Sign cells on one closed nontrivial rational chart segment.
Vertex-only mode is a diagnostic. A PASS in that mode covers only vertices."""
from pathlib import Path
import sys,json,math
from itertools import product
from fractions import Fraction as F
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'methods'))
from window_solver import decide,centered
from sextic import Signs,t
from verify_contacts import Range,solve
def check(case,chart,l,r,vertices=False):
    assert chart in (-1,1) and -1<=l<r<=1
    def walk(C,param):
        assert param is None
        C.left=C.base(l.denominator*t-l.numerator)
        C.right=C.base(r.denominator*t-r.numerator)
        yield from C.cells()
    return decide(case,walker=walk,chart=chart,edges=not vertices)
data=dict(P=['254','108','279.4','270.5'],H=['.5','.3','.040','.5'],tau='703/400000')
case=dict(centered(data),plus='1/500')
l,r=F(-3,4),F(-4249,10000)
q=list(map(F,['254','107.7','279.44','270']))
def direction(p,T):
    d,a,b,c=map(Range,p)
    L=Range(1)+T*T
    X=d-a*(Range(1)-T*T)/L;Y=Range(-2)*a*T/L
    N=X*X+Y*Y
    return next((m,w) for m,w in solve(X,Y,(b*b-N-c*c)/(Range(2)*c),N) if w.l>0)
if __name__=='__main__':
    if not __debug__:raise ValueError
    b=case['box']
    assert all(m<=x<=n for m,x,n in zip(b['l'],q,b['u']))
    k=max(abs((B*B+C*C-R*R)/(2*B*C)) for B,C,R in product([b['l'][2],b['u'][2]],[b['l'][3],b['u'][3]],[b['l'][0]-b['u'][1],b['u'][0]+b['u'][1]]))
    print('transmission',k,math.degrees(math.acos(k)))
    print([360+2*math.degrees(math.atan(x)) for x in (l,r)])
    z={}
    for v in (True,False):
        res=check(case,1,l,r,v)
        assert res['status']==('PASS' if v else 'REJECT')
        z['vertices' if v else 'full']=res
    T=Range(F(-17,40))
    m,w=direction(q,T);x,y=direction(b['p'],T)
    tau=F(case['minus'])
    assert m.l>x.h and (m*x+w*y).h<(1-tau*tau)/(1+tau*tau)
    print(z)
    (here/'window.json').write_text(json.dumps(dict(case=case,left=l,right=r,chart=1,point=q,**z),default=str,indent=1))

