"""Generate the stratified design set deterministically. All retained measurements are rational."""
import json,random,itertools,statistics
from fractions import Fraction as Q
from pathlib import Path
from math import acos,degrees
BASE=Path(__file__).resolve().parent
def features(P,H):
    D,A,B,C=P
    (d,D1),(a,A1),(b,B1),(c,C1)=[(p-h,p+h) for p,h in zip(P,H)]
    assert min(d,a,b,c)>0
    margin=min(d-A1-max(B1-c,C1-b),b+c-D1-A1)/D
    worst=max(abs((i*i+j*j-r*r)/(2*i*j)) for i,j,r in itertools.product([b,B1],[c,C1],[d-A1,D1+A1]))
    return margin,worst,d-A1>=C1
def cases():
    draw=random.Random(837521)
    u=draw.randint
    keys=list(itertools.product(range(3),range(3),range(3),range(3),range(2),range(3)))
    seen=set()
    for idx,(i,j,k,w,o,r) in enumerate(keys):
        for trial in range(1,50001):
            A=u(*[(510,1390),(1610,2890),(3210,4990)][i])
            C=u(3300,19600)
            B=(C*u(*[(6600,8900),(9700,10300),(11100,15400)][j])+5000)//10000
            G=[10000,A,B,C]
            pattern=[[1]*4,[1]*4,[1,4,2,6]][w][:]
            if w==1:pattern[u(0,3)]=10
            scale=u(20,95)
            h=[Q(x*scale*v,10000*max(pattern)) for x,v in zip(G,pattern)]
            m,s,mon=features(G,h)
            lb,ub=[(20,200),(300,900),(1500,3500)][k]
            if not lb<=10000*m<=ub or tuple(G) in seen:continue
            p=[Q(x)+o*a*b/3 for x,a,b in zip(G,[1,-1,1,-1],h)]
            assert all(a/max(1,b)<=Q(1,100) for a,b in zip(h,p))
            assert Q(1,20)<=p[1]/p[0]<=Q(1,2)
            assert s<1 and m>0
            seen.add(tuple(G))
            yield dict(id='G%03d'%(idx+1),stratum=[i,j,k,w,o,r],proposals=trial,mid=G,
                       P=list(map(str,p)),H=list(map(str,h)),margin=str(m),cos_max=str(s),monotone=mon,
                       transmission_deg=degrees(acos(float(s))),subset=not o and s*s<=Q(3,4))
            break
        else:raise ArithmeticError(idx)
def original():
    data=json.loads((BASE.parent/'code/benchmark_cases.json').read_text())
    rows=[]
    for c in data:
        if c['group']!='public-fixed':continue
        p,h=[list(map(Q,c[key])) for key in ['P','H']]
        check=features(p,h)
        rows.append(dict(id=c['id'],A_series=c['id'].startswith('A'),equal=p[2]==p[3],mono=check[-1],both=check[-1] and p[2]==p[3]))
    return rows
if __name__=='__main__':
    if not __debug__:raise ValueError('enable assertions')
    a=list(cases());b=original()
    for fn,records in [('sample',a),('original',b)]:
        (BASE/(fn+'.json')).write_text(json.dumps(records,indent=2)+'\n')
    print('n,monotone,subset,draws',len(a),sum(x['monotone'] for x in a),sum(x['subset'] for x in a),sum(x['proposals'] for x in a))
    print('public',len(b),{k:sum(x[k] for x in b) for k in b[0] if k!='id'})

