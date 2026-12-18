"""Paired fixed-box thresholds. Assertions are part of verification."""
from ablate import solve,centered,settings,here,F
from matched import cases,cache_reset,clear_cache
from contact import prove
from verify_contacts import check
from statistics import median,mean
import sys,json,gc,time

ids=(0,1,5,6)
factors=('1/2','9/10','11/10','2')

def timed(fn,*args):
    cache_reset(); clear_cache(); gc.collect()
    t=time.perf_counter_ns()
    res=fn(*args)
    return res,time.perf_counter_ns()-t

def decide(c,k):
    return solve(centered(c),*settings['P6'],vertices=(k=='V'))

def run(out):
    with (out/'queries.jsonl').open('x') as g:
        for r in range(4):
            for j in range(4):
                i=ids[(r+j)%4]
                c=cases[i]
                z,btime=timed(prove,c['P'],c['H'])
                rec=dict(id=c['id'],P=c['P'],H=c['H'],**z)
                assert rec['certified']
                _,vtime=timed(check,rec)
                rows=[]
                for m in range(4):
                    l=(m+r)%4
                    f=factors[l]
                    tau=str(F(f)*F(z['tau']))
                    for k in (('V','P6') if (r+l)%2 else ('P6','V')):
                        answer,ns=timed(decide,dict(c,tau=tau),k)
                        assert answer['status']==('PASS' if l>=2 else 'REJECT')
                        rows.append(dict(factor=f,tau=tau,method=k,ns=ns,**answer))
                print(json.dumps(dict(round=r,proof=rec,build=btime,verify=vtime,queries=rows)),file=g,flush=True)
                print(r,c['id'],flush=True)

def audit(out):
    data=list(map(json.loads,(out/'queries.jsonl').read_text().splitlines()))
    assert len(data)==16
    stats={}
    for i in ids:
        c=cases[i]
        group=[d for d in data if d['proof']['id']==c['id']]
        assert [d['round'] for d in group]==list(range(4))
        rec=group[0]['proof']
        assert all(d['proof']==rec and len(d['queries'])==8 for d in group)
        assert all(c[k]==rec[k] for k in ('P','H')) and rec['certified']
        check(rec)
        stats[c['id']]=z={k:median(d[k] for d in group) for k in ('build','verify')}
        setup=z['build']+z['verify']
        qr={}
        for f in factors:
            rows=[[r for r in d['queries'] if r['factor']==f] for d in group]
            assert sorted(tuple(q['method'] for q in pair) for pair in rows)==[('P6','V')]*2+[('V','P6')]*2
            expect='PASS' if F(f)>1 else 'REJECT'
            assert all(r['status']==expect and F(r['tau'])==F(f)*F(rec['tau']) for pair in rows for r in pair)
            qr[f]={k:median(r['ns'] for pair in rows for r in pair if r['method']==k) for k in ['V','P6']}
        z['medians']=qr
        for mix,fs in [('early',factors[:2]),('pass',factors[2:]),('all',factors)]:
            a,b=[mean(qr[f][k] for f in fs) for k in ['V','P6']]
            z[mix]=dict(V=a,P6=b,setup=setup,ratio=(setup/(b-a) if b>a else None),
                first_model=(int(setup//(b-a))+1 if b>a else None))
        s=0;cost=[]
        for f in factors:
            s+=qr[f]['P6']-qr[f]['V']
            cost.append(s-setup)
        z['cumulative_ns_saved']=cost
    (out/'queries_summary.json').write_text(json.dumps(stats,indent=2))
    for cid,z in stats.items():print(cid,[round(x/1e6,3) for x in (z['build'],z['verify'],z['all']['V'],z['all']['P6'])],z['all']['first_model'])

if __name__=='__main__':
    if not __debug__:raise ValueError
    folder=here/sys.argv[1]
    if '--audit' not in sys.argv:run(folder)
    audit(folder)
