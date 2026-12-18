"""Replay archived cases, or compare the three most demanding passing allocations."""
from pathlib import Path
import argparse,json
from sextic import direct6,Q,Box
from check4r import v3,direct
root=Path(__file__).resolve().parents[1]
def read(n):return list(map(json.loads,(root/'results'/n).read_text().splitlines()))
def runs(name,choose):
    rows=json.loads((root/'code'/(name+'_cases.json')).read_text())
    refs=read(name+'_six.jsonl')
    assert len(rows)==len(refs)
    selected=0
    for row,ref in zip(rows,refs):
        assert row['id']==ref['id']
        if choose and row['id'] not in choose:continue
        r=direct6(Box.from_lists(row['P'],row['H']),Q(row['tau']))
        for k in ['ok','charts_checked','sign_cells','max_degree']:assert getattr(r,k)==ref[k]
        assert r.max_degree<=6
        print(ref['id'],r.ok,r.sign_cells,r.max_degree,flush=True)
        selected+=1
    assert selected and (not choose or selected==len(set(choose)))
def limit():
    rows=read('allocation.jsonl')
    for tag in ['coupler','proportional','relative']:
        a=max((r for r in rows if r['pattern']==tag and r['ok']),key=lambda r:Q(r['parameter']))
        for solver in (direct6,direct,v3):
            r=solver(Box.from_lists(a['nominal'],a['widths']),Q(a['tau']))
            print(tag,a['parameter'],solver.__name__,r,flush=True)
            assert r.ok
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions must be enabled')
    p=argparse.ArgumentParser()
    p.add_argument('group',choices=['benchmark','precision','limits'])
    p.add_argument('ids',nargs='*')
    a=p.parse_args()
    if a.group=='limits':limit()
    else:runs(a.group,a.ids)

