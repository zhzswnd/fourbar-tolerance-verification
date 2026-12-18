"""Selected first replicates only, whole and reduced interval budgets and off-centre asymmetric controls."""
from fractions import Fraction as Q
import time,json,sys,os,gc
from pathlib import Path
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent/'methods'))
from reduced import instance,cache_reset
from endpoint import decide
from sympy.core.cache import clear_cache
options=dict(interval_bits=128,wholebox_depth=24,wholebox_visited_cap=128,
             exact_seed_t_strings=['0','-1','1','-1/2','1/2'])
def asymmetric(row):
    p=row['P'];g=row['mid'];h=list(map(Q,row['H']))
    box=dict(p=p,l=list(map(str,[x-y for x,y in zip(g,h)])),u=list(map(str,[x+y for x,y in zip(g,h)])))
    return dict(box=box,plus='1/100',minus='1/80')
def test(data):
    targets=[r for r in data if r['stratum'][4:]==[0,0]]
    for idx,row in enumerate(targets):
        case=dict(P=row['P'],H=row['H'],tau='1/100')
        record=dict(id=row['id'],margin=row['stratum'][2])
        for method in (('whole','reduced') if idx%2==0 else ('reduced','whole')):
            cache_reset();gc.collect()
            start=time.perf_counter_ns()
            result=instance(method,case,options).walk()
            elapsed=time.perf_counter_ns()-start
            if result['status']!='UNKNOWN':
                cache_reset()
                assert instance(method,case,options).replay(result)['status']==result['status']
            record[method]=dict(status=result['status'],visited=result['visited'],ns=elapsed)
        assert len({record[k]['status'] for k in ('whole','reduced')}-{'UNKNOWN'})<=1
        yield record
    for row in data:
        if row['stratum'][3:]!=[0,1,0]:continue
        case=asymmetric(row)
        clear_cache();gc.collect()
        start=time.perf_counter_ns()
        result=decide(case)
        elapsed=time.perf_counter_ns()-start
        yield dict(id=row['id'],margin=row['stratum'][2],asymmetric=result,ns=elapsed)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    with (root/'comparisons.jsonl').open('w') as f:
        for rec in test(json.loads((root/'sample.json').read_text())):
            print(json.dumps(rec),file=f,flush=True)

