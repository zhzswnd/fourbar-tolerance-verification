"""Matched warm wall-clock timing. Six-arm Williams order; 6 rounds."""
from ablate import solve,settings,centered,here
from benchmark import opt,instance,cache_reset,clear_cache,cases,hashes
import sys,platform,json,hashlib,gc,time,gzip
from pathlib import Path
arms=list(settings)+['whole']
def schedule():
    for r in range(6):
        for j in range(len(cases)):
            i=(j+r)%len(cases)
            for slot,w in enumerate((0,1,5,2,4,3)):
                yield r,i,slot,arms[(r+i+w)%6]
def fingerprints():
    return {**{'methods/'+n:v for n,v in hashes().items()},
            **{'trials/'+n:hashlib.sha256((here/n).read_bytes()).hexdigest() for n in ('matched.py','ablate.py')}}
def run(out):
    out.mkdir(exist_ok=False)
    (out/'setup.json').write_text(json.dumps(dict(arms=arms,rounds=6,python=sys.version,
      system=platform.platform(),options=opt,hashes=fingerprints()),indent=2))
    with (out/'raw.jsonl').open('w') as f,gzip.open(out/'whole.jsonl.gz','wt') as g:
        for r,i,slot,k in schedule():
            case=cases[i]
            cache_reset();clear_cache();gc.collect()
            t=time.perf_counter_ns()
            z=instance(k,case,opt).walk() if k=='whole' else solve(centered(case),*settings[k])
            ns=time.perf_counter_ns()-t
            row=dict(round=r,slot=slot,id=case['id'],arm=k,ns=ns,status=z['status'])
            if k=='whole':
                row['visited']=z['visited']
                print(json.dumps(dict(**row,record=z)),file=g,flush=True)
            else:row.update(z)
            print(json.dumps(row),file=f,flush=True)
            if slot==5:print(r,i,flush=True)
if __name__=='__main__':
    if not __debug__:raise ValueError
    run(here/sys.argv[1])

