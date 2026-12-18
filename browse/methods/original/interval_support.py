# Exact helper-only extraction for the audited whole-box S1-near replay.
# Provenance: original verify.py kept the suspect candidate checker alongside these primitives.
# No candidate generation, gating, or replay logic is included in this module.

from fractions import Fraction as Q

from math import isqrt

from functools import lru_cache

import hashlib

import json

B = 1 << 128

EXPECTED_SHA = 'd3551883b4b36a3e0e6be86c7c070cb983a5cb89027f7a1a4228ef69e60255cf'

S1 = 'S1-near'

def require(test, msg):
    if not test:
        raise ValueError(msg)

class I:
    """Closed interval endpoints stored as integer multiples of 2^-128."""
    __slots__ = ('l', 'h')
    def __init__(self, l, h):
        self.l, self.h = l, h
    def __add__(x, y):
        return I(x.l + y.l, x.h + y.h)
    def __neg__(x):
        return I(-x.h, -x.l)
    def __sub__(x, y):
        return x + -y
    def __mul__(x, y):
        v = (x.l*y.l, x.h*y.h, x.h*y.l, x.l*y.h)
        return I(min(v)//B, -(-max(v)//B))
    def __truediv__(x, y):
        if y.h < 0:
            return -x / -y
        if y.l <= 0:
            raise ArithmeticError('denominator not proved positive')
        return x * I(B*B//y.h, -(-B*B//y.l))
    def sq(x):
        a, b = x.l*x.l, x.h*x.h
        return I(0 if x.l <= 0 <= x.h else min(a,b)//B, -(-max(a,b)//B))
    def sqrt(x):
        if x.l <= 0:
            raise ArithmeticError('radicand not proved strictly positive')
        a, b = isqrt(x.l*B), isqrt(x.h*B)
        return I(a, b + (b*b != x.h*B))
    def intersect(x, y):
        r = I(max(x.l,y.l),min(x.h,y.h))
        require(r.l <= r.h, 'independent interval enclosures disjoint')
        return r

def rat(q):
    q = Q(q)*B
    return I(q.numerator//q.denominator, -(-q.numerator//q.denominator))

Z, O = rat(0), rat(1)

class D:
    """Natural interval evaluation and first derivative w.r.t. chart t."""
    __slots__ = ('v', 'd')
    def __init__(self, v, d=Z):
        self.v, self.d = v, d
    def __add__(x, y):
        return D(x.v+y.v,x.d+y.d)
    def __neg__(x):
        return D(-x.v,-x.d)
    def __sub__(x, y):
        return x + -y
    def __mul__(x, y):
        return D(x.v*y.v,x.d*y.v+x.v*y.d)
    def __truediv__(x, y):
        v = x.v/y.v
        return D(v,(x.d-v*y.d)/y.v)
    def sq(x):
        s = x.v*x.d
        return D(x.v.sq(),s+s)
    def sqrt(x):
        v = x.v.sqrt()
        return D(v,x.d/(v+v))

@lru_cache(maxsize=128)
def C(q):
    return D(rat(q))

def add(x,y): return (x[0]+y[0],x[1]+y[1])

def mul(k,x): return (k*x[0],k*x[1])

def dot(x,y): return x[0]*y[0]+x[1]*y[1]

def j(x): return (-x[1],x[0])

def norm2(x): return x[0].sq()+x[1].sq()

EX = (C(1),C(0))

def unit(chart,t):
    den = C(1)+t.sq()
    u = ((C(1)-t.sq())/den,(t+t)/den)
    return u if chart == 0 else (-u[0],-u[1])

def rocker(q,u):
    d,a,b,c = q
    r = add((C(d),C(0)),mul(C(-a),u))
    p = norm2(r)
    k = p+C(c*c-b*b)
    h = (C((b+c)**2)-p)*(p-C((b-c)**2))
    e = mul(C(1)/(C(2*c)*p), add(mul(-k,r),mul(h.sqrt(),j(r))))
    return e,r

def regular(p,h):
    d,a,b,c = p
    margins = (d-a-abs(b-c)-sum(h), b+c-d-a-sum(h))
    require(all(x>y>=0 for x,y in zip(p,h)) and min(margins)>0,'not strictly regular')
    return [str(x) for x in margins]

def tau_pair(tau):
    return (1-tau*tau)/(1+tau*tau),2*tau/(1+tau*tau)

def bounds(bitpath):
    lo,hi=Q(-1),Q(1)
    for ch in bitpath:
        require(ch in '01','non-binary path')
        mid=(lo+hi)/2
        if ch=='0': hi=mid
        else: lo=mid
    return lo,hi

def complete(paths):
    s=sorted(paths)
    require(not any(b.startswith(a) for a,b in zip(s,s[1:])), 'overlapping, repeated or non-leaf paths')
    require(sum((Q(1,2**len(p)) for p in s),Q(0))==1,'gap in required closed chart cover')

def load_cases(path):
    raw=path.read_bytes()
    require(hashlib.sha256(raw).hexdigest()==EXPECTED_SHA, 'wrong frozen benchmark file')
    return {x['id']:x for x in json.loads(raw)}
