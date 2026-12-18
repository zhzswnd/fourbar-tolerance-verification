"""Rational Taylor coefficients through s^14. s times an analytic series in x=s^2."""
from fractions import Fraction as Q
from math import comb
def mul(a,b):
    return [sum(a[j]*b[i-j] for j in range(i+1)) for i in range(8)]
def power(a,n):
    p=[1]+[0]*7
    for _ in range(n):p=mul(p,a)
    return p
def div(a,b):
    c=[]
    for i in range(8):c.append(Q(a[i]-sum(c[j]*b[i-j] for j in range(i)),b[0]))
    return c
def arc(a):
    return [sum(Q(comb(2*j,j),4**j*(2*j+1))*power(a,2*j+1)[i-j] for j in range(i+1)) for i in range(7)]
m=[1,0,0,Q(-1,2),0,0,0,0]
p=[1,8,0,Q(1,2),0,0,0,0]
c=[1,4]+[0]*6
z=[1,0]+mul(m,p)[1:7]
d=[1]
for i in range(1,8):d.append(Q(z[i]-sum(d[j]*d[i-j] for j in range(1,i)),2))
D=[1]+[x/2 for x in d[1:]]
def f(d,c):
    v=mul(d,d)[1:]+[0]
    v[0]+=1
    return div([x+y for x,y in zip(v,mul(c,c))],[2*x for x in mul(d,c)])
w=[1]+[0]*7
a,b=f(D,c),div(c,d)
assert b[:7]==f(d,m)[:7]==f(d,p)[:7]
print('f0/s, fmax/s: ',[list(map(str,u[:7])) for u in (a,b)])
L=[2*u-v-t for u,v,t in zip(arc(a),arc(b),arc(w))]
print('imbalance, odd powers 1..13:',*L)
assert L[:6]==[0,0,0,0,2,-63]
for r,target in [(m,[0]*6+[Q(1,8)]),(p,[0,0,32])]:
    gap=[u-v for u,v in zip(arc(f(w,r)),arc(w))]
    print('corner gap:',*gap)
    assert gap[:len(target)]==target
