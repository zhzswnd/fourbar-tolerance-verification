"""Theory only. Displayed values from the independent length formula."""
from pathlib import Path
import math,sys
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parents[1]

def phi(d,t,a=20,b=80,c=100):
    t=math.radians(t)
    x,y=d-a*math.cos(t),-a*math.sin(t)
    r=math.hypot(x,y)
    return math.degrees(math.atan2(y,x)+math.acos((b*b-r*r-c*c)/(2*c*r)))
mpl.rcParams.update({'font.size':9,'font.family':'DejaVu Sans','svg.fonttype':'path',
                      'svg.hashsalt':'fourbar10','axes.spines.top':False,'axes.spines.right':False})
fig,(a,b)=plt.subplots(1,2,figsize=(6.35,2.55),gridspec_kw={'width_ratios':[1.45,1]})
fig.subplots_adjust(left=.115,right=.98,bottom=.2,top=.83,wspace=.42)
for ax,title in zip((a,b),['(a)  Paired rocker angles','(b)  Near the minimum']):
    ax.set_title(title,loc='left',weight='bold',size=9)
    ax.set_xlabel('Ground length (mm)')
    ax.grid(axis='y',color='#dddddd',linewidth=.5)
    ax.tick_params(labelsize=8)
a.axhline(-.1,color='#913735',lw=1.1,dashes=[5,2])
a.text(80,-.094,'Lower limit',ha='center',color='#913735',size=8)
ds=[75+i/100 for i in range(1001)]
for t,col,style,label in [(-.5,'#ac5700','--','−0.5°'),(0,'#143963','-','0°'),(.5,'#007969',':','+0.5°')]:
    a.plot(ds,[phi(d,t)-phi(75,t) for d in ds],ls=style,color=col,label=label,lw=1.6)
a.set_xticks([75,77.5,80,82.5,85],['75','77.5','80','82.5','85'])
a.set_ylim(-.19,.13)
a.axhline(.1,color='#913735',lw=1.1,dashes=[5,2])
a.legend(ncol=3,frameon=False,fontsize=8,handlelength=1.6,handletextpad=.4,columnspacing=.85,loc='upper center')
a.set_ylabel('Change from 75 mm (°)')
def tip(d):return 150000*math.sin(math.radians(phi(d,0)-phi(80,0)))
ds=[79+i/100 for i in range(201)]
b.plot(ds,list(map(tip,ds)),color='#143963',lw=1.6)
for d in [79,79.5,80,80.5,81]:
    b.plot(d,tip(d),'o',ms=4,mfc='white',mec='#143963')
    if abs(d-80)==.5:b.text(d+(.19 if d<80 else -.19),tip(d)+1.25,'%.2f'%tip(d),ha='center',size=8)
b.set_xticks([79,79.5,80,80.5,81],['79','79.5','80','80.5','81'])
b.set_yticks([0,4,8,12,16]);b.set_ylim(-1,17)
b.set_ylabel('Tip displacement (μm)')
fig.savefig(root/'robust/prediction.svg',metadata={'Date':None})


