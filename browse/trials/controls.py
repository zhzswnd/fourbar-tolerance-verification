"""Regressions for equality, two rounding effects and the ten endpoint controls."""
from ablate import solve,settings,centered,here,F
from matched import cases
from degrees import degrees
import json,sys

def run(out):
    if not __debug__:raise ValueError('assertions required')
    four=dict(id='4D',P=['504/5','126/5','65','65'],H=['8/5','2/5','5/21','5/21'],tau='1/21')
    box=centered(four)['box']
    point=box['u'][:2]+box['l'][2:]
    u,v=(F(-63,65),F(16,65)),(F(-84,85),F(13,85))
    for (d,a,b,c),(x,y) in [(box['p'],u),(point,v)]:
        assert x*x+y*y==1 and y>0 and (d+a+c*x)**2+(c*y)**2==b*b
    dot=u[0]*v[0]+u[1]*v[1]
    det=u[0]*v[1]-u[1]*v[0]
    assert det/(1+dot)==F(four['tau'])
    rec=dict(point=point,nominal=u,actual=v,dot=dot,det=det,tau=det/(1+dot))
    with (out/'controls.jsonl').open('x') as f:
        def emit(c,z,**extras):
            print(json.dumps(dict(case=c,results=z,**extras),default=str),file=f,flush=True)
            print(c['id'],[x['status'] for x in z.values()],flush=True)
        q=dict(cases[6],id='near',H=['.5','.3','.04012','.5'])
        cost=dict(cases[6],id='rounded-cost',H=['.3654','.3','.2797','.3069'])
        for c in [q,cost]:
            t=centered(c)
            z={k:solve(t,*settings[k]) for k in ('D6','P6','O6')}
            assert len(set(x['status'] for x in z.values()))==1
            if c is q:
                z['degrees']=degrees(dict(box=t['box'],plus_deg='0.382',minus_deg='0.382'))
                assert (z['degrees']['status'],z['P6']['status'])==('PASS','REJECT')
            emit(c,z)
        z={k:solve(centered(four),*s) for k,s in settings.items()}
        assert all(x['status']=='PASS' for x in z.values())
        emit(four,z,contact=rec)
        for c in json.loads((here.parent/'methods/controls.json').read_text()):
            z={k:solve(c,*settings[k]) for k in ('D8','P6','O6')}
            assert set(x['status'] for x in z.values())=={c['expected'].replace('ACCEPT','PASS')}
            emit(c,z)
if __name__=='__main__':run(here/sys.argv[1])
