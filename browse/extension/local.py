"""All comparisons use Q(sqrt(r)). Floating point is for reporting gap sizes only."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import math,json,statistics
root=Path(__file__).resolve().parents[1]
def pos(x,y,r):
    if x>=0 and y>=0:return x>0 or y>0
    if x<=0 and y<=0:return False
    return (x*x>r*y*y if x>0 else x*x<r*y*y)
def run(ends):
    a=sum(ends[1])/2;b=ends[2][1];n=a*a+b*b
    best=None
    for d,c,j in product(ends[0],ends[3],[-1,1]):
        x=(n-d*d-c*c)/(2*d*c);r=1-x*x
        assert r>0
        # u=(a V+j b JV)/n. ux=p+q sqrt(r), uy=m+k sqrt(r)
        p,q=a*(d+c*x)/n,-j*b*c/n
        m,k=j*b*(d+c*x)/n,a*c/n
        u=float(p)+float(q)*math.sqrt(float(r));v=float(m)+float(k)*math.sqrt(float(r))
        gaps=[]
        for D,A,B,C in product(*ends):
            h=D+C*x
            X=h*h+C*C*r+A*A-B*B-2*A*(h*p+C*k*r)
            Y=-2*A*(h*q+C*m)
            if not pos(X,Y,r):break
            # stable angle difference using the residual as a half-angle quadratic
            z=float(X)+float(Y)*math.sqrt(float(r))
            T=2*float(C)*((float(D)-float(A)*u)*math.sqrt(float(r))+float(A)*v*float(x))
            K=float(D*D+A*A+C*C-B*B)-2*float(D*A)*u
            gap=2*math.atan(z/(T+math.sqrt(max(0,T*T-z*(2*K-z)))))
            gaps.append(gap*1e6)
        if len(gaps)==16 and (best is None or min(gaps)>best['gap']):
            best=dict(d=str(d),c=str(c),j=j,gap=min(gaps))
    assert best and best['gap']>0
    return best
if __name__=='__main__':
    if not __debug__:raise ValueError
    cases=json.loads((root/'survey/sample.json').read_text())
    prev=list(map(json.loads,(root/'survey/contacts.jsonl').read_text().splitlines()))
    assert len(cases)==len(prev)==486
    out=[]
    for s,y in zip(cases,prev):
        assert s['id']==y['id']
        H=list(map(F,s['H']))
        ends=[(g-h,g+h) for g,h in zip(s['mid'],H)]
        assert all(0<a<b for a,b in ends) and all(d-a>abs(b-c) and d+a<b+c for d,a,b,c in product(*ends))
        assert H[1] not in [H[0],H[3]]
        out.append(dict(id=s['id'],grid=y['local'] is not None,subset=s['subset'],**run(ends)))
    for sample in [out,[r for r in out if not r['grid']],[r for r in out if r['subset']]]:
        gaps=[r['gap'] for r in sample]
        print(len(gaps),min(gaps),statistics.median(gaps),max(gaps),sum(x>.1 for x in gaps),sum(x>1 for x in gaps))
    (root/'extension/local.json').write_text(json.dumps(out,indent=1))
    # Separate controls for Theorem 2 outside the width pattern of the survey.
    for h in ((1,1,1,1),(0,1,0,0),(1,1,0,0),(0,1,0,1)):
        b=[(F(m-j),F(m+j)) for m,j in zip((10,2,8,10),h)]
        assert all(d-a>abs(x-c) and d+a<x+c for d,a,x,c in product(*b))
        print('control',h,run(b))

