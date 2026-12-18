"""Full-cycle angular optimization with a filled closure disk. Dimensions in mm."""
from fractions import Fraction as Q
from pathlib import Path
import sys, csv
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'code'))
from sextic import Box,direct6
from contact import dot,unit,I,S
P=tuple(map(Q,['254','108','279.4','270.5']))
cap=tuple(map(Q,['.5','.3','.5','.5']))
tau=Q(1,300)
def verify(h,rho):
    assert all(0<=x<=y for x,y in zip(h,cap))
    he=list(h);he[2]+=rho
    ans=direct6(Box.from_lists(P,he),tau)
    assert ans.max_degree<=6
    if ans.ok:assert ans.charts_checked==56
    return ans.ok

def reject(t,b,z):
    # z = reductions from the noncoupler caps, b = EFFECTIVE half-width
    u=I((1-t*t)/(1+t*t)),I(2*t/(1+t*t))
    x,y=unit(P,u)
    co,si=I((1-tau*tau)/(1+tau*tau)),I(2*tau/(1+tau*tau))
    ex,ey=x*co+y*si,y*co-x*si
    assert ey.l>0
    d,a,B,c=P
    w=(I(d-cap[0]+z[0])-I(a+cap[1]-z[1])*u[0]+I(c-cap[3]+z[2])*ex,
       -I(a+cap[1]-z[1])*u[1]+I(c-cap[3]+z[2])*ey)
    F=dot(w,w)-I((B+b)**2)
    assert F.r<0
    return str(Q(-((-F.r*10**10)//S),10**10))

def main():
    if not __debug__: raise ValueError("enable assertions")
    Box.from_lists(P,('.5','.3','.55','.5'))
    s=Q('1.3')
    L,U=Q('.04008692'),Q('.04008693')
    x,y=Q('.01131742'),Q('.01131743')
    print('Upper bounds on trial residuals (mm^2)')
    print('coupler',reject(Q('.21963054'),U,[0]*3))
    for i in range(3):
        print('simplex',i,reject(Q('.21725716'),Q('.05'),[x*int(i==j) for j in range(3)]))
    # Positive-floor control for the same objective at 50 micrometres.
    floor=Q('.02')
    for i in range(3):
        print('floor_simplex',i,reject(Q('.21225075'),Q('.07'),[Q('.03429570')*int(i==j) for j in range(3)]))
    alt=(cap[0],Q('.26570429'),floor,cap[3])
    assert min(alt)>=floor and verify(alt,Q('.05')) and sum(alt)==Q('1.28570429')
    print('PASS 0.020 mm floor, 50 um: [1.28570429, 1.28570430) mm')
    base=tuple(map(Q,['.5','.3','.04','.5']))
    w=csv.writer(sys.stdout,lineterminator='\n')
    w.writerow('rho_um fixed_box hd ha hb hc sum_lower sum_upper loss_percent'.split())
    for um in [0,5,10,20,50]:
        r=Q(um,1000)
        old=verify(base,r)
        assert old==(um==0)
        h=(cap[0],cap[1],L-r,cap[3]) if r<L else (cap[0],cap[1]-y,Q(0),cap[3])
        assert verify(h,r)
        lo=sum(h);hi=s+U-r if r<L else s-x
        assert hi-lo==Q('1e-8')
        loss1,loss2=(100*(1-hi/(s+L)),100*(1-lo/(s+U)))
        assert round(loss1,4)==round(loss2,4)
        w.writerow([um,'PASS' if old else 'REJECT',*[f'{float(v):.8f}' for v in (*h,lo,hi)],f'{abs(float(loss1)):.4f}'])
if __name__=='__main__':main()


