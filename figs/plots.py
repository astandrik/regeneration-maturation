"""Static, real-size vector figures. Requires NumPy and Matplotlib."""
from pathlib import Path
from fractions import Fraction as Q
import csv,os
os.environ.setdefault("SOURCE_DATE_EPOCH","1798279200")
from orx_figstyle import TEXT,PALETTE,figure_grid,figure,use_style,save,panel_labels
import numpy as np
import matplotlib as mpl
from matplotlib.lines import Line2D
from matplotlib.ticker import PercentFormatter

use_style()
mpl.rcParams.update({'svg.hashsalt':'platynereis-day700-v1','axes.spines.right':False,
    'axes.spines.top':False,'axes.linewidth':.5,'font.size':8,'axes.labelsize':8,
    'xtick.labelsize':7.4,'ytick.labelsize':7.4,'legend.fontsize':7.4,'axes.unicode_minus':True})
P=Path(__file__).resolve().parent
blue=PALETTE['blue'];red=PALETTE['red'];green='#007758';grey='#546672'
ink='#123848';mid='#A3B6BF';soft='#DCE6E9'
def rows(k):
    with (P.parent/k).open() as f:return list(csv.DictReader(f))
def store(f,key):save(f,str(P/key))
def style(a):
    a.set_axisbelow(True)
    a.grid(axis='y',linewidth=.42,color=soft)
    a.tick_params(length=2.4,color=grey)
    for k in ('left','bottom'):a.spines[k].set_color(grey)

def plot_time():
    data=rows('results/horizons.csv')
    f,axes=figure_grid(2,2,width=TEXT,ratio=.79,sharex='col',sharey='row')
    for col,e in enumerate('12'):
        v=[q for q in data if q['series']==e]
        x=np.array([int(q['h'])for q in v])
        for i,(metric,title)in enumerate([('total','Total'),('post','After maturation')]):
            a=axes[i,col]
            style(a)
            l,u=[np.array([float(Q(z[metric+'_'+end]))for z in v]) for end in ['min','max']]
            color=blue if i==0 else green
            a.fill_between(x,l,u,alpha=.20,color=color,linewidth=0)
            for yy in [l,u]:a.plot(x,yy,lw=1,color=color)
            a.axhline(0,color=grey,ls=(0,(3,2)),lw=.7)
            a.set_xlim(178,705);a.set_xticks([200,300,400,500,600,700])
            if i==0:
                a.set_ylim(-7,134);a.set_yticks([0,30,60,90,120])
                a.tick_params(labelbottom=False)
            else:
                a.set_ylim(-11,11);a.set_yticks([-10,-5,0,5,10])
                a.set_xlabel('Age at cutoff (days)')
            if not col:
                a.set_ylabel('Gain in days alive' if i==0 else 'Gain in mature days')
                if i==1:
                    j=next(j for j,t in enumerate(x)if t==365)
                    a.vlines(365,l[j],u[j],color=ink,lw=1.7)
                    a.plot([365,365],[l[j],u[j]],'_k',ms=4)
                    a.annotate('Day 365',xy=(365,u[j]),xytext=(319,5),
                                arrowprops=dict(arrowstyle='-',lw=.65,color=ink),color=ink)
            else:a.tick_params(labelleft=False)
    panel_labels(axes,labels=['(a)  HE-02','(b)  HE-04','(c)  HE-02','(d)  HE-04'])
    store(f,'horizons')

def plot_timepoint():
    r=next(z for z in rows('certificates/extra_visits.csv') if (z['arm'],z['rank'])==('2H','10'))
    pm,m,pt,d=[int(r[k])for k in ['a','b','c','d']]
    fig,a=figure(TEXT,.444)
    a.set_ylim(-.8,2.7);a.set_xlim(pm-1.1,d+.74)
    a.set_xticks([pm,m,pt,d])
    a.set_xlabel('Age (days)')
    a.set_yticks([1.3,.15],['6.5 days','4.5 days'])
    for w in [pm,m,pt,d]:
        a.vlines(w,-.55,2.12,color=mid,lw=.7,ls=(0,(3,2)))
    a.plot([pm,m],[2.07,2.07],lw=2.2,color=blue,solid_capstyle='butt')
    a.plot([pt,d],[2.07,2.07],lw=2.2,color=red,solid_capstyle='butt')
    for l,h,txt,color in [(pm,m,'Maturation visit interval',blue),(pt,d,'Death visit interval',red)]:
        a.plot(l,2.07,'o',color=color,mfc='white',ms=4)
        a.plot(h,2.07,'o',color=color,ms=4)
        a.text((l+h)/2,2.34,txt,ha='center',color=ink,fontsize=7.7)
    t=float(Q(r['hold_D']))
    for gap,row,key in [(4.5,.15,'short'),(6.5,1.3,'long')]:
        u=float(Q(r['M_'+key]))
        assert u+gap==t
        a.plot([u,t],[row,row],lw=2.1,color=green)
        a.scatter([u],[row],s=26,color=blue,edgecolor='white',linewidth=.5,zorder=5)
        a.scatter([t],[row],s=27,color=red,edgecolor='white',linewidth=.5,marker='s',zorder=5)
        a.text(u,row-.33,f'{u:.2f}',ha='center',color=ink,fontsize=7.3)
    a.annotate(f'Same death at {t:.2f}',xy=(t,.71),xytext=(t+.46,.71),
               va='center',ha='left',color=ink,fontsize=7.35)
    a.vlines(t,.23,1.22,color=red,lw=.76)
    for key in ['left','top','right']:a.spines[key].set_visible(False)
    a.tick_params(axis='y',length=0,pad=1.8)
    store(fig,'visits')

def plot_slack():
    data=rows('results/joint_front.csv')
    f,ax=figure_grid(1,2,width=TEXT,ratio=.481,sharey=True)
    for k,e in enumerate('12'):
        a=ax[k];style(a)
        rs=[r for r in data if r['series']==e]
        for what,mark,color,desc in [('floor_at_47','s',blue,'47-day cap'),('share','o',red,'Unrestricted')]:
            y=[float(Q(v[what]))*100 for v in rs]
            x=[int(v['px'])for v in rs]
            a.plot(x,y,color=color,lw=1.15,marker=mark,markersize=3.4,
                   markerfacecolor='white' if mark=='s' else color,markeredgewidth=.95)
            a.text(6.3,y[3]+4.0,desc,fontsize=7.2,ha='center',color=ink)
        a.axhline(50,ls=(0,(3,2)),lw=.85,color=grey,zorder=0)
        a.set_xticks(x);a.set_xlim(2.65,10.4);a.set_ylim(40,100)
        a.yaxis.set_major_formatter(PercentFormatter(100,decimals=0))
        a.set_xlabel('Reading allowance (pixels)')
        if k==0:a.set_ylabel('Minimum share before maturation')
    panel_labels(ax,['(a)  HE-02','(b)  HE-04'])
    store(f,'stress')

if __name__=='__main__':
    plot_time();plot_timepoint();plot_slack()

