"""Independent Fraction bounds for survey certificates, local omissions and precision witness."""
from pathlib import Path
import sys,json
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'code'))
from verify_contacts import Range,check,solve,F,product,root
def direction(q,j,t):
    d,a,b,c=map(F,q)
    X=d-a*j*(1-t*t)/(1+t*t);Y=-a*j*2*t/(1+t*t);n=X*X+Y*Y
    return next((m,w) for m,w in solve(Range(X),Range(Y),Range((b*b-n-c*c)/(2*c)),Range(n)) if w.l>0)
if __name__=='__main__':
    if not __debug__:raise ValueError
    t=F(11,50)
    m,n=direction(['254','108','279.4','270.5'],1,t)
    x,y=direction(['253.5','108.3','279.44012','270'],1,t)
    assert (x*m+y*n).h<F(89999,90001)
    print('Strict rejection at t=11/50 confirmed')
    a=json.loads((root/'survey/sample.json').read_text())
    b=list(map(json.loads,(root/'survey/contacts.jsonl').read_text().splitlines()))
    assert len(a)==len(b)==486
    cnt=0
    for r,z in zip(a,b):
        p=z['proof'];assert r['id']==z['id']
        check(dict(r,vertex=p['v'],**p),midpoint=r['mid'])
        w=z['local']
        if w:
            j,t=w['chart'],F(w['t'])
            ends=[(i-F(h),i+F(h)) for i,h in zip(r['mid'],r['H'])]
            assert abs(t)<=1 and abs(j)==1 and all(l<=F(x)<=u for x,(l,u) in zip(w['q'],ends))
            assert direction(w['q'],j,t)[0].l>max(direction(q,j,t)[0].h for q in product(*ends))
            cnt+=1
    assert cnt==416
    print('486 verified cycle certificates and',cnt,'local witnesses')
