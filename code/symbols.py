"""Construct a visit witness which also passes additional extreme-marker checks."""
from fractions import Fraction as F
from itertools import product
from collections import Counter
from calendar_check import prior
from vertical import dates
from stages import ROOT,MED,read,write
from ledgers import options,analyze
from reversal import check

P,Q=F(9,2),F(13,2)

def alt_bands(g):
    stream=read(ROOT/'inputs/alternate.csv')
    return {k:[(int(v['low']),int(v['high'])) for v in stream
               if v['group']==g and v['kind']==k] for k in 'UTMR'}

def both(g,px=F(1,2)):
    a,b=(dates(g,px,'ref',mode) for mode in ('visual','center'))
    alt=alt_bands(g)
    return {k:[(max(l,L,x),min(h,H,y)) for (l,h),(L,H),(x,y) in
               zip(a[k],b[k],alt[k],strict=True)] for k in a}

def tables(g):
    cases=[()]
    w=both(g)
    for i in range(16):
        nxt=[]
        for z in cases:
            for b,d in options(g,w,i):
                if z and (b<z[-1][0] or d<z[-1][1]):
                    continue
                if i==8 and (b+z[-1][0]!=2*MED[g][1] or d+z[-1][1]!=2*MED[g][0]):
                    continue
                nxt.append(z+((b,d),))
        cases=nxt
    return cases

def feasible(a,b,c,d,p,q):
    # Choose strictly interior ages to stay clear of boundary conventions.
    hiD=min(d,b+p)
    loD=max(c,a+q)
    hiM=min(b,d-q)
    loM=max(a,c-p)
    if hiM<=loM or hiD<=loD:
        return None
    return F(hiM+loM,2),F(hiD+loD,2)

def valid(path,p,q):
    return all(feasible(prior(b),b,prior(d),d,p,q) is not None for b,d in path)

def gap(path):
    return sum(d-b for b,d in path)

def create():
    menu={g:tables(g) for g in ['2C','2H']}
    scores=analyze('both',{g:both(g) for g in menu},{})
    paths=[]
    table=[]
    for g,z in menu.items():
        assert scores['n'+g[-1]]==len(z)
        direct=[p for p in z if valid(p,P,Q)]
        table.append(dict(arm=g,options=len(z),old_duration_range=sum(valid(p,4,6) for p in z),
                          new_duration_range=len(direct),min_sum=min(map(gap,direct)),
                          max_sum=max(map(gap,direct))))
        paths.append(direct)
    # Among witnesses of the two-duration condition, match the observed post sums.
    # Use the smallest common sum, then lexicographic order of the two paths.
    s,control,treated=min((gap(c),c,h) for c,h in product(*paths) if gap(c)==gap(h))
    result=[]
    for g,z in [('2C',control),('2H',treated)]:
        check(g,z,[dates(g,F(1,2),'ref',a) for a in ('visual','center')]+[alt_bands(g)])
        for rank,(b,d) in enumerate(z,1):
            a,c=prior(b),prior(d)
            sameM,sameD=feasible(a,b,c,d,P,Q)
            r=dict(arm=g,rank=rank,a=a,b=b,c=c,d=d,hold_D=sameD,hold_M=sameM)
            for name,w in [('short',P),('long',Q)]:
                assert a<sameD-w<b<=c<sameM+w<d
                assert a<sameM<b<=c<sameD<d
                r['M_'+name]=sameD-w
                r['D_'+name]=sameM+w
            result.append(r)
    write(ROOT/'certificates/extra_visits.csv',result)
    write(ROOT/'results/extra_visits.csv',table)
    print('PASS additional symbols, options',table,'equal gap total',s)
if __name__=='__main__':
    create()
