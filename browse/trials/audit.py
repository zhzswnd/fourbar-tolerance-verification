"""Check balances, reproduce timing table and replay determinate interval results."""
from matched import *
from statistics import median
from collections import Counter
from queries import audit
from cross import items
def read(n):return list(map(json.loads,(out/(n+'.jsonl')).read_text().splitlines()))
out=here/'recorded'
if not __debug__:raise ValueError
setup=json.loads((out/'setup.json').read_text())
assert setup['hashes']==fingerprints() and setup['options']==opt
raw=read('raw')
assert len(raw)==288
with gzip.open(out/'whole.jsonl.gz','rt') as stream:runs=list(map(json.loads,stream))
assert len(runs)==48
n=0
for r,(j,i,s,k) in zip(raw,schedule()):
    assert (r['round'],r['id'],r['slot'],r['arm'])==(j,cases[i]['id'],s,k)
    if k=='whole':
        rec=runs.pop(0);z=rec.pop('record')
        assert rec==r and z['status']==r['status']
        if z['status']!='UNKNOWN':
            cache_reset()
            assert instance(k,cases[i],opt).replay(z)['status']==z['status']
            n+=1
    else:assert r['status'] in ('PASS','REJECT') and r['degree']<=int(k[1:])
print('replayed',n)
tot=Counter()
for c in cases:
    a=[r for r in raw if r['id']==c['id']]
    ans=set(z['status'] for z in a)-{'UNKNOWN'}
    assert len(ans)==1
    row=[]
    for k in arms:
        data=[r for r in a if r['arm']==k]
        assert sorted(r['slot'] for r in data)==list(range(6))
        assert len({r['status'] for r in data})==1
        t=median(r['ns'] for r in data)/1e9
        tot[k]+=t
        row.append(('*' if data[0]['status']=='UNKNOWN' else '')+format(t,'.3f'))
        if k!='whole':
            for m in ('cells','candidates'):tot[k+m]+=data[0][m]
    print(c['id'],*ans,*row)
print(tot)
audit(out)
if '--matched' not in sys.argv:
    results=read('cross')
    assert len(results)==len(list(items()))==173
    for z,(name,case,ref) in zip(results,items()):
        assert name==z['id'] and ref==z['ref'] and set(ref.values())<={z['status'],'UNKNOWN'}
    print(Counter((tuple(z['ref']),z['status']) for z in results))
    print(Counter(z['status'] for z in results if 'whole' in z['ref'] and 'UNKNOWN' in z['ref'].values()))
