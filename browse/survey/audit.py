from sample import cases,original,BASE,json,Q
from collections import Counter
import statistics
if not __debug__:raise ValueError
a=list(cases())
assert a==json.loads((BASE/'sample.json').read_text()) and original()==json.loads((BASE/'original.json').read_text())
b=[json.loads(x) for x in (BASE/'contacts.jsonl').read_text().splitlines()]
assert len(a)==len(b)==486 and all(x['id']==y['id'] and not y['proof']['unresolved'] for x,y in zip(a,b))
for name,key in [('margin',2),('ratio',1),('crank',0),('width',3),('offset',4),('subset',-1),('monotone',-2)]:
    for j in range(3 if 0<=key<4 else 2):
        t=[y for x,y in zip(a,b) if (x['stratum'][key] if key>=0 else x[name])==j]
        print(name,j,len(t),sum(y['local'] is not None for y in t),max(y['approx_local_rad'] for y in t))
print('proposals',sum(q['proposals'] for q in a),'equal',sum(q['mid'][2]==q['mid'][3] for q in a),'abs sampled difference',max(abs(y['approx_peak_gap_rad']) for y in b))
print('original', [sum(x[k] for x in original()) for k in ('A_series','equal','mono','both')])
comp=[json.loads(x) for x in (BASE/'comparisons.jsonl').read_text().splitlines()]
for k in ['whole','reduced','asymmetric']:print(k,Counter(r[k]['status'] for r in comp if k in r))
for name,key in [('margin',lambda x:x['stratum'][2]),('transmission',lambda x:int(Q(x['cos_max'])**2<=Q(3,4))+int(Q(x['cos_max'])**2<=Q(1,2))),('monotone',lambda x:int(x['monotone']))]:
    for j in range(2 if name=='monotone' else 3):
        t={x['id']:y for x,y in zip(a,b) if key(x)==j}
        w=[q for q in comp if 'whole' in q and q['id'] in t]
        print(name,j,len(t),sum(y['local'] is not None for y in t.values()),round(statistics.median(y['contact_ns'] for y in t.values())/1e6,3),len(w),[(sum(q[k]['status']=='UNKNOWN' for q in w),round(statistics.median(q[k]['ns'] for q in w)/1e6,2)) for k in ['whole','reduced']])

