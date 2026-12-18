"""Recompute sum, max and individual-edge Heron screens on the same inputs.
Comparisons use exact squared radian bounds. No sampling can certify acceptance."""
from sextic import Box,Q,direct6
from check4r import leak,Leak,reduced_allowance,sample_rejection
from itertools import product
from collections import Counter
from pathlib import Path
import json
root=Path(__file__).resolve().parents[1]
def bounds(b):
    old=leak(b)
    (dl,du),a,(_,B),(cl,cu)=b.ends
    groups=[(dl,du) if old.fixed_ground is None else (old.fixed_ground,),a,
            (cl,cu) if old.fixed_rocker is None else (old.fixed_rocker,)]
    axes=[i for i in range(3) if len(groups[i])==2]
    h=[b.widths[i] for i in (0,1,3)]
    def bound(eta,vertices):
        m=min(4*p*c*c-(w-p-c*c)**2 for d,a,c in vertices
              for p in ((d-a)**2,(d+a)**2) for w in (B*B,B*B+eta))
        return Leak(eta,m if m>0 else None,None,None,None)
    def key(cap):return Q(cap.eta**2,cap.denom_sq) if cap.denom_sq else float('inf')
    mx=bound(max(h[i]**2 for i in axes),product(*groups))
    candidates=[]
    for i in axes:
        pairs=groups[:];pairs[i]=(None,)
        for z in product(*pairs):
            candidates.append(bound(h[i]**2,[z[:i]+(r,)+z[i+1:] for r in groups[i]]))
    per=max(candidates,key=key)
    assert key(per)<=key(mx)<=key(old)
    return dict(sum=old,maximum=mx,edge=per)
def run(r):
    b=Box.from_lists(r['P'],r['H']);tau=Q(r['tau'])
    y=dict(id=r['id'],group=r['group'])
    reject=sample_rejection(b,tau)
    known={}
    # Test the tightest sufficient bound first. Infer only identical queries.
    for method,cap in reversed(list(bounds(b).items())):
        t=reduced_allowance(tau,cap)
        if reject:status='REJECT'
        elif t is None:status='REFER'
        else:
            if t not in known:known[t]=direct6(b,t,edges=False).ok
            status='PASS' if known[t] else 'REFER'
        y[method]=dict(status=status,eta=cap.eta,m=cap.denom_sq,tightened=str(t))
    return y
if __name__=='__main__':
    if not __debug__:raise ValueError('assertions required')
    records=json.loads((root/'code/benchmark_cases.json').read_text())
    refs=list(map(json.loads,(root/'results/benchmark_six.jsonl').read_text().splitlines()))
    assert len(records)==len(refs)==65
    with (root/'results/edge_screen.jsonl').open('w') as out:
        counts=Counter()
        for r,truth in zip(records,refs):
            y=run(r)
            assert y['id']==truth['id']
            for k in ['sum','maximum','edge']:
                s=y[k]['status'];assert s=='REFER' or truth['ok']==(s=='PASS')
                counts[(y['group'],k,s)]+=1
            print(json.dumps(y),file=out,flush=True)
        print(counts)

