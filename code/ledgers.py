"""Every compatible HE-04 ledger, not one reconstruction.

All sums are doubled before optimization. Real dates are used inside open-left,
closed-right detection intervals. Displayed intervals for group differences are open.
"""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json
from stages import ROOT,MED,intervals,write
from reversal import common_bands
from calendar_check import prior,visit

def scores(m,t):
    g=t-m;u=m-prior(m);v=t-prior(t)
    return [2*g,2*u,2*v,2*(g-v),2*(g+u),2*g-v,2*(g+u)-v,
            2*(g-v)+u,2*g+u]
def options(g,b,k):
    L=max(b[i][k][0]for i in 'UMR')
    H=min(b[i][k][1]for i in 'UMR')
    d,h=b['T'][k]
    for x in range(L,H+1):
        if visit(g,x):
            for t in range(max(x+1,d),h+1):
                if visit(g,t):yield x,t

def extreme(g,b):
    # For each last pair retain a count and a separate optimizing path
    # for each signed linear functional. Sorted ranks suffice to test if
    # a pairing exists. The score uses no information about the pairing.
    paths={(0,0):(1,[(0,())]*18)}
    for k in range(16):
        nxt={}
        for m,t in options(g,b,k):
            v=[y for x in scores(m,t)for y in (x,-x)]
            family=[z for (u,w),z in paths.items()if u<=m and w<=t and
                    (k!=8 or (m+u==MED[g][1]*2 and t+w==MED[g][0]*2))]
            if not family:continue
            opt=[]
            for j,x in enumerate(v):
                cost,path=max(r[j]for n,r in family)
                opt.append((cost+x,path+((m,t),)))
            nxt[m,t]=sum(n for n,r in family),opt
        paths=nxt
        if not paths:return 0,[]
    ans=[max(r[j]for n,r in paths.values())for j in range(18)]
    return sum(n for n,r in paths.values()),ans

def analyze(label,bands,cert):
    C,c=extreme('2C',bands['2C'])
    H,h=extreme('2H',bands['2H'])
    if not C or not H:return None
    def add(r,i,sgn):return F(sgn*r[2*i+int(sgn<0)][0],32)
    def upper(r,i):return add(r,i,1)
    def lower(r,i):return add(r,i,-1)
    def diff(i,j,side):
        return (upper(h,i)-lower(c,j))if side=='max'else(lower(h,i)-upper(c,j))
    wl=lower(h,1)+lower(c,1)
    wd=lower(h,2)+lower(c,2)
    x=dict(mode=label,nC=C,nH=H,pairs=C*H,
           recorded_lo=diff(0,0,'min'),recorded_hi=diff(0,0,'max'),
           min_WM=wl,min_WD=wd)
    for k,i,j in [('free',3,4),('Tmid',5,6),('Mmid',7,8)]:
        x[k+'_core_L']=diff(i,j,'max')
        x[k+'_core_U']=diff(j,i,'min')
        x[k+'_hull_L']=diff(i,j,'min')
        x[k+'_hull_U']=diff(j,i,'max')
    margin=min(-x['free_core_L'],x['free_core_U'])
    x['fix_T_slack']=min(margin,wl/2)
    x['fix_M_slack']=min(margin,wd/2)
    if label in ['primary3','primary5','primary10','common6']:
        cert[label]={'C':c,'H':h}
    return x

def main():
    rows=[];cert={}
    for px in range(1,13):
        for approach,file,ax in [('primary','reference.csv','base'),('second','second.csv','base'),
                                  ('piece','reference.csv','piecewise'),('outer','reference.csv','outer'),
                                  ('common',None,None)]:
            b={g:intervals(g,px,file=file,axis=ax)if file else common_bands(g,px)
               for g in ['2C','2H']}
            row=analyze(approach+str(px),b,cert)
            if row:rows.append(row)
    write(ROOT/'results/ledgers.csv',rows)
    (ROOT/'certificates/ledger_paths.json').write_text(json.dumps(cert,separators=(',',':'))+'\n')
    print('PASS grid search over',len(rows),'nonempty designs')
    for row in rows:
        if row['mode']in ('primary3','primary5','primary10','common6','second5','piece5','outer10'):
            print(row['mode'],*[str(row[k]) for k in ('nC','nH','free_core_L','free_core_U','Tmid_core_L',
                                                       'Tmid_core_U','Mmid_core_L','Mmid_core_U','fix_T_slack','fix_M_slack')])
if __name__=='__main__':main()

