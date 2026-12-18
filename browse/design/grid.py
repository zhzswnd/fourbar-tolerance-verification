"""Exact finite grid search. Python 3.9+ and SymPy 1.14.0, assertions enabled."""
import sys,json,math,csv
from pathlib import Path
from itertools import product
from dataclasses import asdict
from fractions import Fraction as Q
from collections import Counter
out=Path(__file__).resolve().parent
sys.path.insert(0,str(out.parent/'code'))
from sextic import Box,direct6
from check4r import Residual,sign_rad
if not __debug__: raise RuntimeError('Enable assertions')
P=(12700,5400,13970,13525)   # dimensions in 0.02 mm
cap=(25,15,25,25)
tau=Q(1,300)
Box.from_lists(P,cap)
# Exact cost unit lcm(1,...,25) avoids approximate comparisons.
L=math.lcm(*range(1,26))
def probe(k):
    m,n=k,100
    a=Residual(P,tau,n*n-m*m,2*m*n,n*n+m*m,-1)
    def rejects(h):
        q=(P[0]-h[0],P[1]+h[1],P[2]+h[2],P[3]-h[3])
        return all(sign_rad(f,g,a.H)>0 for f,g in a.vertex(q,-1))
    return rejects
# Only rejection by a strict lower-trial vertex violation on chart +.
phase_codes=(20,15,25,10,30,5,0,35,40)
probes=[(k,probe(k)) for k in phase_codes]
log=[]
def full(h):
    res=direct6(Box.from_lists(P,h),tau)
    log.append(dict(h=h,**asdict(res)))
    if res.ok:assert res.max_degree<=6 and res.charts_checked==56
    return res.ok
def run():
    grid=list(product(*(range(1,i+1) for i in cap)))
    # Selection in decreasing S followed by screening on demand.
    memo={}
    freq=Counter()
    def feasible(h):
        if h not in memo:
            for k,rej in probes:
                if rej(h):
                    freq[k]+=1
                    memo[h]=False
                    break
            else:memo[h]=full(h)
        return memo[h]
    objective={h:(sum(h),L//h[0]+L//h[1]+L//h[3],L//h[2]) for h in grid}
    def cost(h,w=Q(1)):
        _,z,b=objective[h]
        return w.denominator*z+w.numerator*b
    def first(rows,w=Q(1)):
        # Lexicographic tie-breaking, no uniqueness asserted.
        return next((h for h in sorted(rows,key=lambda h:cost(h,w)) if feasible(h)),None)
    def row(h,w=Q(1)):
        return dict(weight=str(w),d=h[0],a=h[1],b=h[2],c=h[3],S=str(Q(sum(h),50)),J=str(Q(cost(h,w)*50,L*w.denominator)))
    bins={n:[] for n in range(4,91)}
    for h in grid:bins[sum(h)].append(h)
    front=[]
    last=math.inf
    for n in reversed(bins):
        # Only a strictly smaller objective could improve on a larger total.
        h=first([h for h in bins[n] if cost(h)<last])
        if h is not None:
            last=cost(h)
            front.append(row(h))
            print('front',row(h),float(Q(row(h)['J'])),flush=True)
    sensitivity=[]
    for w in [Q(1,4),Q(1,2),Q(1),Q(2),Q(4)]:
        h=first(grid,w)
        sensitivity.append(row(h,w))
        print('weight',row(h,w),float(Q(row(h,w)['J'])),flush=True)
    for name,rows in [('front',front),('weights',sensitivity)]:
        with (out/(name+'.csv')).open('w',newline='') as f:
            wr=csv.DictWriter(f,fieldnames=rows[0].keys())
            wr.writeheader()
            wr.writerows(rows)
    record=dict(step_mm='1/50',caps=cap,grid_size=len(grid),probe_order=phase_codes,
                screened_by_phase=dict(freq),full_queries=log,unique_tested=len(memo),objective_skips=len(grid)-len(memo))
    assert len(grid)==234375 and len(log)+sum(freq.values())==len(memo)
    print('calls',len(log),'passes',sum(r['ok'] for r in log),'probe rejection',freq,'objective skips',len(grid)-len(memo))
    (out/'grid.json').write_text(json.dumps(record,indent=2,default=str)+'\n')
if __name__=='__main__':run()
