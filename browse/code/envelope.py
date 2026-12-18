"""Angular extrema and endpoint-only extrema on a diagnostic 0.1 degree grid.
All classifications in the paper use continuous tests. This plot is descriptive."""
import numpy as np
import matplotlib.pyplot as plt
from itertools import product
from pathlib import Path
from matplotlib.lines import Line2D
out=Path(__file__).resolve().parents[1]/'figures'
ang=np.linspace(0,360,3601);x=np.cos(np.radians(ang));y=np.sin(np.radians(ang))
P=np.array([254.,108.,279.4,270.5])
def phi(d,a,b,c):
    X=d-a*x;Y=-a*y;n=X**2+Y**2
    return np.arctan2(Y,X)+np.arccos((b*b-n-c*c)/(2*c*np.sqrt(n)))
ref=phi(*P)
def curves(h):
    bounds=list(zip(P-h,P+h))
    values=np.array([phi(*v) for v in product(*bounds)])
    lo=values.min(0);hi=values.max(0);al=lo.copy();active=np.zeros(len(lo),dtype=int)
    b=bounds[2][1]
    def consider(k,v,w,candidate):
        ok=(bounds[k][0]<v)&(v<bounds[k][1])&(candidate>0)&(candidate<np.pi)&w
        win=ok&(candidate<al)
        active[win]=k+1;al[win]=candidate[win]
    for a,c in product(bounds[1],bounds[3]):
        ey=(b+a*y)/c
        for sig in (-1,1):
            ex=sig*np.sqrt(np.maximum(0,1-ey**2))
            consider(0,a*x-c*ex,np.abs(ey)<=1,np.arctan2(ey,ex))
    for d,c in product(bounds[0],bounds[3]):
        for s,j in product((-1,1),repeat=2):
            perp=(d*y+s*b)/c
            par=j*np.sqrt(np.maximum(0,1-perp**2))
            consider(1,d*x+c*par,np.abs(perp)<=1,np.arctan2(par*y+perp*x,par*x-perp*y))
    for d,a in product(bounds[0],bounds[1]):
        z=d-a*(x+1j*y);n=abs(z)**2
        c=np.sqrt(np.maximum(0,n-b*b))
        consider(3,c,n>b*b,np.angle((-c+1j*b)*z))
    return [np.degrees(u-ref) for u in [al,hi,lo]]+[active]
cases=[np.array(h) for h in [[.5,.3,.1,.5],[.5,.3,.04,.5],[.38,.30,.26,.32]]]
C=[curves(h) for h in cases]
names=['coupler100','coupler040','mixed']
for n,(l,u,v,a) in zip(names,C):
    print(n,ang[np.argmin(l)],min(l),ang[np.argmax(u)],max(u),'edge gain deg',max(v-l),'active counts',np.unique(a,return_counts=True))
np.savetxt(out/'cycle.csv',np.column_stack([ang]+[v for c in C for v in c]),delimiter=',',header=','.join(['phase_deg']+[n+'_'+k for n in names for k in ('full_lower_deg','full_upper_deg','vertex_lower_deg','edge_code')]),comments='')
colors=['#b64219','#243e64','#006c60']
limit=np.degrees(2*np.arctan(1/300))
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8.3,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.75,'pdf.fonttype':42,'svg.hashsalt':'4r'})
fig,(ax,bx)=plt.subplots(1,2,figsize=(6.34,2.93),gridspec_kw={'width_ratios':[1.18,1]})
fig.subplots_adjust(left=.105,right=.985,top=.83,bottom=.30,wspace=.39)
labels=['Coupler ±0.10','Coupler ±0.04','Mixed grid']
for j,(lo,hi,_,a) in enumerate(C):
    kw=dict(color=colors[j],ls=['--','-','-.'][j],lw=[1.05,1.1,1.1][j])
    ax.plot(ang,1000*(lo+limit),**kw,label=labels[j])
    bx.plot(ang,1000*(lo+limit),**kw)
ax.axhline(0,ls=':',color='#292929',lw=1)
bx.axhline(0,ls=':',color='#292929',lw=1)
np.savetxt(out/'cycle_margin.csv',np.column_stack([ang]+[1000*(c[0]+limit) for c in C]),delimiter=',',header=','.join(['phase_deg']+[n+'_mdeg' for n in names]),comments='')
ax.set(xlim=(0,360),xticks=np.arange(0,361,90),ylim=(-36,365),yticks=[0,100,200,300],xlabel='Crank angle (deg)',ylabel='Margin (mdeg)')
bx.set(xlim=(0,55),xticks=[0,15,30,45],ylim=(-28,85),xlabel='Crank angle (deg)',yticks=[-20,0,20,40,60,80],ylabel='Margin (mdeg)')
ax.set_title('(a)  Full cycle',loc='left',weight='bold',fontsize=9.4,pad=8)
alpha=np.degrees(2*np.arctan(.25))
bx.axvline(alpha,ls=':',c='#565656',lw=.9)
bx.text(alpha+1.2,70,'28.07°',fontsize=8)
bx.set_title('(b)  Lower margin',loc='left',weight='bold',fontsize=9.4,pad=8)
fig.legend(*ax.get_legend_handles_labels(),loc='lower center',ncol=3,frameon=False,handlelength=2.7,columnspacing=1.5,fontsize=8.1)
for suf in ['svg','pdf','png']:fig.savefig(out/('cycle.'+suf),dpi=190)


