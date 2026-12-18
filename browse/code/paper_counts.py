"""Reconcile paper counts with the original records, without retiming methods."""
from pathlib import Path
import json,sys,runpy
from fractions import Fraction as Q
from collections import Counter
root=Path(__file__).resolve().parents[1]
def records(name):return json.loads((root/name).read_text('utf8'))
if not __debug__:raise ValueError('enable assertions')
rows=list(map(json.loads,(root/'trials/recorded/raw.jsonl').read_text().splitlines()))
cases=[p['id'] for p in records('methods/inputs.json')]
for arm in ('D12','D8','D6','P6','O6'):
    for j in range(6):
        r=[e for e in rows if e['arm']==arm and e['round']==j]
        assert len(r)==8 and sorted(e['id'] for e in r)==sorted(cases)
        vals={q['id']:(q['candidates'],q['cells']) for q in r}
        if j==0:base=vals
        assert base==vals
    pairs,cells=map(sum,zip(*base.values()))
    v=[base[k][0] for k in cases]
    assert v==([56,56,56,35,56,56,56,25] if arm[0]=='D' else [38,38,56,24,38,38,38,18])
    assert (pairs,cells)=={'P6':(288,2575),'O6':(288,1145)}.get(arm,(396,3647))
    print(arm,'pairs in source order',v,'sum',pairs,'cells',cells)
z=records('results/sturm.json')
n=[sum(q['lists'] for q in z if q['id'].startswith('design')==flag) for flag in (False,True)]
n.extend(sum(q[k] for q in z) for k in ('polys','groups'))
print('Sturm lists, lists, polynomials, groups',n)
assert n==[544,560,12954,8700]
d=records('design/grid.json')
g=[d['grid_size'],d['objective_skips'],sum(d['screened_by_phase'].values()),len(d['full_queries']),sum(x['ok'] for x in d['full_queries'])]
assert g==[234375,212603,21759,13,9] and g[0]==sum(g[1:4])
print('grid, skipped, point failures, full, full passes',g)
q=records('extension/local.json')
summary=[len(q),sum(r['grid'] for r in q),sum(r['subset'] for r in q),sum(r['grid'] and r['subset'] for r in q)]
assert summary==[486,416,91,83]
print('survey, grid witnesses, subset, subset grid witnesses',summary)
assert Q('0.04485593017830')-Q('0.04485592722387')==Q('2.95443e-9')
assert Q('0.04485593025985')-Q('0.04485592717755')==Q('3.08230e-9')
print('strict cycle gap bounds (rad)', '2.95443e-9','3.08230e-9')
sys.path.insert(0,str(root/'code'))
eq=runpy.run_path(str(root/'code/equality.py'),run_name='__main__')
assert sum(eq['leaves'].values())==202
print('certified leaves',sum(eq['leaves'].values()))
