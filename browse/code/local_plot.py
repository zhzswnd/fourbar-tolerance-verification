"""Local envelope diagnostic using the certified phase and a free ground coordinate."""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
from local_edge import check
o=Path(__file__).resolve().parents[1]/'figures'
cert=check()
t=float(cert['t']);s=2*np.arctan(t);tau=float(cert['tau'])
def angle(d,a,b,c):
    z=d-a*np.exp(1j*s)
    return np.angle(z)+np.arccos((b**2-abs(z)**2-c**2)/(2*c*abs(z)))
P=angle(254,108,279.4,270.5)
d=np.linspace(253.5,254.5,1001)
def margin(d):return 1e6*(angle(d,107.7,279.44,270)-P+2*np.arctan(tau))
m=margin(d)
z=np.loadtxt(o/'cycle.csv',delimiter=',',skiprows=1)
sel=(z[:,0]>=306)&(z[:,0]<=322)
gap=np.radians(z[sel,7]-z[sel,5])*1e6
np.savetxt(o/'local_margin.csv',np.c_[d,m],delimiter=',',header='ground_mm,lower_margin_microrad',comments='')
np.savetxt(o/'local_gap.csv',np.c_[z[sel,0],gap],delimiter=',',header='crank_deg,lower_envelope_gap_microrad',comments='')
print(m[0],margin(254),m[-1],gap.max())
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8.3,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.75,'pdf.fonttype':42,'svg.hashsalt':'edge'})
fig,(ax,bx)=plt.subplots(1,2,figsize=(6.34,2.38))
fig.subplots_adjust(left=.088,right=.965,top=.82,bottom=.215,wspace=.35)
ax.plot(d,m,c='#243e64',lw=1.5)
ax.axhline(0,lw=.9,c='#242424',ls=':')
ax.scatter(d[[0,-1]],m[[0,-1]],s=21,c='#006c60',zorder=4)
ax.scatter([254],[margin(254)],marker='x',s=32,c='#b64219',zorder=4)
ax.set(ylabel='Lower margin (µrad)',xlabel='Ground length (mm)',xticks=[253.5,254,254.5],ylim=(-1.78,1.94))
ax.text(254,.16,'Limit',ha='center')
for i,side,dx in [(0,'left',6),(-1,'right',-6)]:
    ax.annotate(f'{m[i]:+.2f} µrad',(d[i],m[i]),xytext=(dx,0),textcoords='offset points',
                ha=side,va='center',color='#006257',size=8)
ax.text(254,-1.60,f'Witness  −{abs(margin(254)):.2f} µrad',ha='center',va='bottom',color='#983613',size=8)
from itertools import product
end=2*np.arctan(-.4249)
offset=np.linspace(-100,0,1001)
mark=np.degrees(2*np.arctan(-.4254)-end)*1000
s=end+np.radians(offset/1000)
P=angle(254,108,279.4,270.5)
vm=1e6*(np.min([angle(*q) for q in product([253.5,254.5],[107.7,108.3],[279.36,279.44],[270,271])],axis=0)-P+2*np.arctan(tau))
edge=margin(254)
print('window',mark,vm[-1],edge[-1])
np.savetxt(o/'window.csv',np.c_[offset,vm,edge],delimiter=',',header='offset_mdeg,vertex_margin_urad,witness_margin_urad',comments='')
bx.axvspan(mark,0,color='#f7dfcd')
bx.text(mark/2,3.15,'48.52 mdeg',ha='center',size=8,color='#75320f')
bx.axhline(0,lw=.9,c='#242424',ls=':')
bx.plot(offset,vm,lw=1.5,c='#006c60')
bx.plot(offset,edge,lw=1.5,c='#b64219',ls='--')
bx.text(-94,3.17,'Lowest vertex',color='#006257',size=8)
bx.text(-96,-1.32,'Ground at 254 mm',color='#983613',size=8)
bx.set(xlim=(-100,0),ylim=(-1.85,4),xticks=[-100,-75,-50,-25,0],ylabel='Lower margin (µrad)',xlabel='Phase relative to window end (mdeg)')
for a,l in zip((ax,bx),['(a)  Fixed phase at 313.949°','(b)  End of the working interval']):
    a.set_title(l,loc='left',fontsize=9.4,pad=8,weight='bold')
for ext in ['svg','pdf','png']:
    fig.savefig(o/('local.'+ext),dpi=220,metadata=({'Date':None} if ext=='svg' else {'CreationDate':None} if ext=='pdf' else {}))



