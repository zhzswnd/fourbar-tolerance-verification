"""Paired trace replay: same recorded calls for each strategy. No time assigned to lookup."""
from pathlib import Path
from fractions import Fraction as F
from statistics import median
import json,sys,time
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'code'))
from contact import proposal,unit,dot,I
def witness(r):
    p,h=[tuple(map(F,r[k])) for k in ('P','H')]
    ends=[(x-y,x+y) for x,y in zip(p,h)]
    (j,t,v),g=proposal(p,h)
    u=I(j*(1-t*t)/(1+t*t)),I(2*j*t/(1+t*t))
    assert dot(unit(p,u),unit(v,u)).r<I((1-g*g)/(1+g*g)).l
    return g
def replay(row,order,mode):
    hascert=mode in ('vertex','all')
    cache=mode in ('cache','all')
    lower=mode in ('witness','all')
    total=row['build']+row['verify'] if hascert else row['witness_ns'] if lower else 0
    steps=[]
    lo,hi=F(0),None
    for x in order:
        if lower and x<1:ans,arm='REJECT','W'
        elif cache and x<=lo:ans,arm='REJECT','C'
        elif cache and hi and x>=hi:ans,arm='PASS','C'
        else:
            arm='V' if hascert else 'P6'
            q,=[q for q in row['queries'] if F(q['factor'])==x and q['method']==arm]
            total+=q['ns'];ans=q['status']
        assert ans==('PASS' if x>1 else 'REJECT')
        if ans=='PASS':hi=x if hi is None else min(x,hi)
        else:lo=max(lo,x)
        steps.append(arm)
    return total/1e6,steps
if __name__=='__main__':
    if not __debug__:raise ValueError
    rows=list(map(json.loads,(here.parent/'trials/recorded/queries.jsonl').read_text().splitlines()))
    f=list(map(F,['1/2','9/10','11/10','2']))
    target=here/'trace.json'
    if '--measure' in sys.argv:
        w=[]
        for row in rows:
            start=time.perf_counter_ns();g=witness(row['proof']);w.append(time.perf_counter_ns()-start)
            assert g==F(row['proof']['tau'])
        target.write_text(json.dumps(w))
    ws=json.loads(target.read_text())
    assert len(ws)==len(rows)==16
    for row,w in zip(rows,ws):row['witness_ns']=w
    for order in (f,f[::-1]):
        for mode in ['full','vertex','witness','cache','all']:
            t=[replay(r,order,mode) for r in rows]
            assert all(s==t[0][1] for v,s in t)
            print(mode,t[0][1],round(median(v for v,s in t),1))
