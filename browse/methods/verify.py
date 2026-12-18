"""Additional general endpoint and degree-input checks. Excluded from timing."""
from pathlib import Path
import json
from degrees import degrees
from endpoint import decide,centered
here=Path(__file__).resolve().parent
def validations():
    for case in json.loads((here/'controls.json').read_text()):
        r=decide(case)
        if r['status']!=case['expected'].replace('ACCEPT','PASS'):raise AssertionError(case)
        yield dict(id=case['id'],result=r)
    cases=json.loads((here/'inputs.json').read_text())
    for i,d in [(3,'0.5'),(4,'1'),(5,'2.865'),(6,'0.382')]:
        case=dict(box=centered(cases[i])['box'],plus_deg=d,minus_deg=d)
        yield dict(id=cases[i]['id'],degrees=d,result=degrees(case))
if __name__=='__main__':
    for row in validations():print(json.dumps(row,default=str),flush=True)
