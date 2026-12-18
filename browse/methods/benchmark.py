"""Warm in-process, balanced, serial benchmark. No hard time cap.
The two interval arms share a logical stop budget. Solve calls only.
"""
import time
before_import=time.perf_counter()
from pathlib import Path
import argparse,hashlib,json,sys,platform,statistics,gc,gzip,os
from endpoint import decide,centered,sp
from reduced import instance,cache_reset
from sympy.core.cache import clear_cache
import mpmath
startup=time.perf_counter()-before_import
base=Path(__file__).resolve().parent
opt=dict(interval_bits=128,wholebox_depth=24,wholebox_visited_cap=1024,
         exact_seed_t_strings=['0','-1','1','-1/2','1/2'])
keys=['deg12','deg6','whole','reduced']
cases=json.loads((base/'inputs.json').read_text())
def solve(case,k):
    if k in ('deg12','deg6'):return decide(centered(case),int(k[3:]))
    return instance(k,case,opt).walk()
def hashes():
    paths=[base/n for n in ['endpoint.py','benchmark.py','inputs.json','reduced.py',
        'original/full_box.py','original/interval_support.py','original/compare_worker.py',
        '../code/sextic.py','../code/scripts/check4r.py','../code/legacy/v3/supplement/exact.py']]
    return {str(p.relative_to(base)).replace('\\','/'):hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}
def bench(out):
    out.mkdir(exist_ok=False)
    start=dict(python=sys.version,system=platform.platform(),processor=platform.processor(),
       ncpu=os.cpu_count(),sympy=sp.__version__,mpmath=mpmath.__version__,imports_s=startup,
       options=opt,sha256=hashes(),repeats=4,methods=keys)
    (out/'setup.json').write_text(json.dumps(start,indent=2))
    with (out/'times.jsonl').open('w') as f,gzip.open(out/'runs.jsonl.gz','wt') as g:
        for r in range(4):
            for j in range(len(cases)):
                i=(j+2*r)%len(cases)
                case=cases[i]
                for slot,w in enumerate((0,1,3,2)):
                    k=keys[(r+i+w)%4]
                    cache_reset();clear_cache();gc.collect()
                    t=time.perf_counter_ns()
                    result=solve(case,k)
                    ns=time.perf_counter_ns()-t
                    row=dict(repeat=r,slot=slot,id=case['id'],method=k,ns=ns,status=result['status'],
                        visited=result.get('visited'),leaves=len(result.get('closed_cells',[])),
                        unresolved=len(result.get('unresolved',[])),reason=result.get('reason'),
                        degree=result.get('degree'),cells=result.get('cells'))
                    print(json.dumps(row),file=f,flush=True)
                    print(json.dumps(dict(**row,result=result)),file=g,flush=True)
                    print(r,i,k,result['status'],round(ns/1e9,4),flush=True)

def audit(out):
    setup=json.loads((out/'setup.json').read_text())
    assert setup['sha256']==hashes() and setup['options']==opt
    rows=list(map(json.loads,(out/'times.jsonl').read_text().splitlines()))
    assert len(rows)==len(cases)*16
    with gzip.open(out/'runs.jsonl.gz','rt') as g:proofs=list(map(json.loads,g))
    assert len(proofs)==len(rows)
    replay=0
    for p,r in zip(proofs,rows):
        result=p.pop('result')
        assert r==p and r['status']==result['status']
        if r['method'] in keys[2:] and r['status']!='UNKNOWN':
            case=next(c for c in cases if c['id']==r['id'])
            cache_reset()
            assert instance(r['method'],case,opt).replay(result)['status']==r['status']
            replay+=1
    print('interval proof replays',replay)
    stats={}
    for c in cases:
        case=c['id']
        data=[r for r in rows if r['id']==case]
        confirmed=set(x['status'] for x in data)-{'UNKNOWN'}
        assert len(confirmed)==1
        stats[case]={}
        for k in keys:
            group=[r for r in data if r['method']==k]
            assert sorted(r['slot'] for r in group)==list(range(4))
            assert sorted(r['repeat'] for r in group)==list(range(4))
            assert len(set(r['status'] for r in group))==1
            if k.startswith('deg'):assert all(r['degree']<=int(k[3:]) and r['status']!='UNKNOWN' for r in group)
            ts=[r['ns']/1e9 for r in group]
            stats[case][k]=dict(status=group[0]['status'],median=statistics.median(ts),
                low=min(ts),high=max(ts),visits=group[0]['visited'],unresolved=group[0]['unresolved'])
        print(case,*(x['status'][0]+' %.4f [%0.4f,%0.4f]'%(x['median'],x['low'],x['high'])
                     for x in stats[case].values()))
    (out/'summary.json').write_text(json.dumps(stats,indent=2))
    for k in keys:print(k,sum(t[k]['median'] for t in stats.values()))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    p=argparse.ArgumentParser()
    p.add_argument('out',type=Path)
    p.add_argument('--check-only',action='store_true')
    args=p.parse_args()
    if not args.check_only:bench(args.out)
    audit(args.out)
