"""Unsmoothed grid-optimal performance and weights. Width 162 mm, illustrative design model."""
import csv,json
from pathlib import Path
from fractions import Fraction as Q
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.ticker import MultipleLocator
out=Path(__file__).resolve().parent
def read(name):
    with (out/(name+'.csv')).open() as f:return list(csv.DictReader(f))
rows=read('front')
weights=read('weights')
with (out.parent/'results'/'allocation.jsonl').open() as f:
    scale=max(Q(v['parameter']) for v in map(json.loads,f) if v['ok'] and v['pattern']=='proportional')
prop=[x*scale for x in map(Q,['.5','.3','.5','.5'])]
continuous=list(map(Q,json.loads((out/'bound.json').read_text())['p']))
navy,teal,orange,pale='#374b64','#00736c','#b3481a','#dbe6ee'
with plt.rc_context({'font.family':'DejaVu Sans','font.size':8.3,'axes.spines.right':False,
 'axes.spines.top':False,'axes.linewidth':.72,'xtick.major.width':.72,'ytick.major.width':.72,
 'mathtext.fontset':'dejavusans','svg.hashsalt':'fourbar-grid','pdf.fonttype':42,
 'savefig.facecolor':'white','svg.fonttype':'path'}):
    fig=plt.figure(figsize=(162/25.4,78/25.4))
    grid=fig.add_gridspec(2,2,left=.102,right=.987,top=.80,bottom=.188,wspace=.385,hspace=.10,width_ratios=[1,1.08],height_ratios=[1,3.1])
    a=fig.add_subplot(grid[1,0]);ah=fig.add_subplot(grid[0,0],sharex=a)
    b=fig.add_subplot(grid[:,1])
    fig.text(.087,.932,'(a)  Equal weights',weight='bold',size=9.4)
    fig.text(.584,.932,'(b)  Grid-optimal allocations',weight='bold',size=9.4)
    a.set(xlim=(1.207,1.352),ylim=(12.58,16),xticks=[1.23,1.26,1.29,1.32,1.35],yticks=[13,14,15,16],xlabel='Sum of half-widths (mm)')
    ah.set(ylim=(31,33.4),yticks=[32])
    ah.tick_params(axis='x',bottom=False,labelbottom=False)
    ah.spines['bottom'].set_visible(False)
    fig.text(.015,.497,r'Reciprocal index (mm$^{-1}$)',rotation=90,va='center')
    for q,y0 in [(a,1),(ah,0)]:
        q.plot([0],[y0],marker=[(-1,-.55),(1,.55)],markersize=8,mec='k',mew=.8,ls='none',transform=q.transAxes,clip_on=False)
        q.grid(axis='y',lw=.52,c='#dce0e4')
        q.set_axisbelow(True)
    xv=[float(Q(v['S'])) for v in rows]
    yv=[float(Q(v['J'])) for v in rows]
    ah.scatter(xv,yv,s=21,c=teal,zorder=4)
    a.scatter(xv,yv,s=21,c=teal,label='Grid frontier',zorder=4)
    for n,(h,label,col,s) in enumerate([(prop,'Proportional',navy,'s'),(continuous,'Continuous',orange,'^')]):
        a.scatter(float(sum(h)),float(sum(1/i for i in h)),s=27,marker=s,c=col,label=label,zorder=4)
    ah.legend(*a.get_legend_handles_labels(),loc='center left',frameon=False,fontsize=7.4,handlelength=1,borderpad=.05,labelspacing=.19,handletextpad=.35)
    ah.annotate('32.33',(xv[0],yv[0]),(-6,0),textcoords='offset points',ha='right',va='center',size=7.7,color=teal)
    a.annotate('12.94',(xv[-1],yv[-1]),(3,25),textcoords='offset points',ha='center',size=7.7,color=teal,arrowprops=dict(arrowstyle='-',lw=.7,color=teal))
    y=[4,3,2,1,0]
    b.set(xlim=(0,1.6),ylim=(-.57,4.57),xticks=[0,.3,.6,.9,1.2],yticks=y,yticklabels=['¼','½','1','2','4'],xlabel='Half-widths (mm)',ylabel=r'Coupler weight $w_b$')
    left=[0]*len(y)
    from matplotlib.patches import Patch
    fig.legend(handles=[Patch(facecolor=c,label=l) for c,l in zip([navy,pale,orange,teal],['Ground','Crank','Coupler','Rocker'])],loc='upper right',bbox_to_anchor=(1,.916),fontsize=7.05,ncol=4,frameon=False,handlelength=.85,columnspacing=.62,handletextpad=.32)
    for key,color,fg in [('d',navy,'white'),('a',pale,'black'),('b',orange,'white'),('c',teal,'white')]:
        width=[int(v[key])/50 for v in weights]
        b.barh(y,width,left=left,height=.67,color=color,edgecolor='white',linewidth=.6)
        for j in range(len(y)):
            b.text(left[j]+width[j]/2,y[j],f'{width[j]:.2f}'.lstrip('0'),size=7.3,ha='center',va='center',color=fg)
        left=[x+z for x,z in zip(left,width)]
    for pos,total in zip(y,left):b.text(total+.022,pos,f'{total:.2f}',size=7.0,va='center')
    b.tick_params(axis='y',length=0,pad=6)
    for ext in ['pdf','svg','png']:fig.savefig(out/('tradeoff.'+ext),dpi=200)

