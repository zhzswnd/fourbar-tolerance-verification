"""Post-freeze direct path-length certificate for A17 (standard library only).
Consumes only cases.json. No phase search, no V8 or oracle imports.
Run python a17_certificate.py [path/to/cases.json] > a17.json
"""
from fractions import Fraction as F
from pathlib import Path
import hashlib, sys, json

def check(condition,reason):
    if not condition: raise ValueError(reason)

def path_certificate(source):
    data=Path(source).read_bytes()
    check(hashlib.sha256(data).hexdigest()=='82edf414cd1b2eeecdb4dfe8c6f516be94cc6a5b4373217c67a265a796122d61','different case file')
    rec,=[r for r in json.loads(data)['cases'] if r['id']=='A17-fixed']
    check(rec['scope']=='cycle','must cover full cycle')
    P=list(map(F,rec['P']))
    w=list(map(F,rec['H']))
    t=F(rec['tau'])
    check(len(P)==len(w)==4 and min(w)>0 and 0<t<1,'domain')
    low=[q-h for q,h in zip(P,w)]
    high=[q+h for q,h in zip(P,w)]
    d,a,b,c=low
    D,A,B,C=high
    r,R=d-A,D+A
    margins=[min(low),r-max(B-c,C-b),b+c-R]
    check(min(margins)>0,'regularity')
    # Along the straight length path q(s), every squared-radius difference
    # r^2 - b^2 - c^2 lies in [r_min^2-b_max^2-c_max^2, r_max^2-b_min^2-c_min^2].
    m=max(abs(r*r-B*B-C*C),abs(R*R-b*b-c*c))
    delta=4*b*b*c*c-m*m
    check(delta>0,'positive squared derivative bound')
    # F=|d i-a u+c e(phi)|^2-b^2. At closure |F_phi|^2>=delta.
    # Each |F_q|<=2 b, so the full line integral is <= numerator/sqrt(delta).
    numerator=2*B*sum(w)
    upper=F('0.01684')
    lower=F('0.01745')
    # arctan(t) >= t-t^3/3 follows from 1/(1+x^2) >= 1-x^2.
    lower_angle=2*(t-t**3/3)
    check(numerator**2<delta*upper**2 and 0<upper<lower<lower_angle,'clearance')
    return dict(id=rec['id'],scope=rec['scope'],provenance='post-freeze R2 analytic bound',P=rec['P'],H=rec['H'],tau=rec['tau'],margins=margins,r_range=[r,R],absolute_squared_difference_bound=m,derivative_square_lower=delta,integral_numerator=numerator,clearance_square=delta*upper**2-numerator**2,error_upper_rad=upper,allowance_lower_rad=lower,arctan_bound_rad=lower_angle,status='ACCEPT')

if __name__=='__main__':
    default=Path(__file__).resolve().parent/'cases.json'
    print(json.dumps(path_certificate(sys.argv[1] if len(sys.argv)>1 else default),default=str,indent=2))
