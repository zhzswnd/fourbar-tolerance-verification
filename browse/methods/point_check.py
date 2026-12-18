"""Independent rational check of each interval rejection in the timing set.
The inherited whole-box traversal uses the phrase "vertex" for every point-probe
reason. The actual payload identifies the reduced V6-edge probe as an EDGE.
Ignore the inherited text, use the payload, and retest a rational realization.
"""
from fractions import Fraction as F
from pathlib import Path
import gzip,json
base=Path(__file__).resolve().parent
inputs={e['id']:e for e in json.loads((base/'inputs.json').read_text())}

def verify(c,w):
    p,h=[list(map(F,c[k])) for k in ('P','H')]
    assert F(w['t'])==0 and w['chart'] in (0,1)
    if 'edge' in w:
        assert w['edge']=='rocker'
        q=list(map(F,w['left']))
        assert q[-1]==p[-1]-h[-1]
        z,y=map(F,(w['shift_lower'],w['shift_upper']))
        assert 0<z<=y<2*h[-1]
        q[-1]+=(z+y)/2
        kind='rocker interior'
    else:
        q=list(map(F,w['q']))
        assert all(abs(x-a)==b for x,a,b in zip(q,p,h))
        kind='vertex'
    assert all(abs(x-a)<=b for x,a,b in zip(q,p,h))
    def cosine(d,a,b,c):
        r=d-a if w['chart']==0 else d+a
        x=(b*b-r*r-c*c)/(2*r*c)
        assert -1<x<1
        return x
    x,y=cosine(*p),cosine(*q)
    u=F(c['tau'])
    z=(1-u*u)/(1+u*u)-x*y
    g=z*z-(1-x*x)*(1-y*y)
    assert z>0 and g>0
    return dict(kind=kind,chart=w['chart'],t=0,q=list(map(str,q)),squared_slack=str(g))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    rows={}
    with gzip.open(base/'recorded/runs.jsonl.gz','rt') as f:
        for row in map(json.loads,f):
            if row['method'] in ('whole','reduced') and row['status']=='REJECT':
                result=verify(inputs[row['id']],row['result']['witness'])
                k=row['id']+' '+row['method']
                item=rows.setdefault(k,dict(repeats=0,point=result))
                assert item['point']==result
                item['repeats']+=1
    assert len(rows)==3 and all(r['repeats']==4 for r in rows.values())
    print(json.dumps(rows,indent=2))
