from pathlib import Path
import json,sys,time,statistics as st,math
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'survey'))
from contacts import dims,base
from variants_core import certified
cases=json.loads((base/'sample.json').read_text())
raw=here/'variant_times.jsonl'
if not __debug__:raise ValueError
if '--measure' in sys.argv:
    with raw.open('w') as f:
        for i,r in enumerate(cases):
            p,b=dims(r)
            for l in range(3):
                k=(l+i)%3
                start=time.perf_counter_ns()
                z=certified(p,b,mode=k)
                ns=time.perf_counter_ns()-start
                print(json.dumps(dict(id=r['id'],mode=k,ns=ns,**z)),file=f)
v=list(map(json.loads,raw.read_text().splitlines()))
assert len(v)==1458
for k in range(3):
    a=[x for x in v if x['mode']==k]
    assert [x['id'] for x in a]==[x['id'] for x in cases]
    print(k,sum(not r['unresolved'] for r in a),sum(r['auto'] for r in a),st.median(r['ns'] for r in a)/1e6)
for k in ['whole','reduced']:
    a=[r[k] for r in map(json.loads,(base/'comparisons.jsonl').read_text().splitlines()) if k in r]
    t=sorted(q['ns']/1e6 for q in a)
    print(k,len(t),st.median(t),t[math.ceil(.9*len(t))-1],max(t),sum(q['status']=='UNKNOWN' for q in a))
