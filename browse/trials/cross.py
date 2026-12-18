"""Pruned open-cell decisions on the original suite and the first survey replicates."""
from ablate import solve,settings,centered,here,F
import json
root=here.parent
def lines(p):
    return list(map(json.loads,(root/p).read_text().splitlines()))
def items():
    for r,s in zip(json.loads((root/'code/benchmark_cases.json').read_text()),lines('results/benchmark_six.jsonl')):
        assert r['id']==s['id']
        yield r['id'],centered(r),{'legacy':'PASS' if s['ok'] else 'REJECT'}
    cases={q['id']:q for q in json.loads((root/'survey/sample.json').read_text())}
    for r in lines('survey/comparisons.jsonl'):
        q=cases[r['id']]
        if 'asymmetric' in r:
            b=dict(p=q['P'],l=[x-F(y) for x,y in zip(q['mid'],q['H'])],u=[x+F(y) for x,y in zip(q['mid'],q['H'])])
            yield r['id'],dict(box=b,plus='1/100',minus='1/80'),dict(asymmetric=r['asymmetric']['status'])
        else:
            yield r['id'],centered(dict(q,tau='1/100')),{k:r[k]['status'] for k in ('whole','reduced')}
if __name__=='__main__':
    if not __debug__:raise ValueError
    with (here/'recorded/cross.jsonl').open('w') as g:
        for name,case,ref in items():
            z=solve(case,*settings['O6'])
            assert set(ref.values())<={z['status'],'UNKNOWN'}
            print(json.dumps(dict(id=name,ref=ref,**z)),file=g,flush=True)
