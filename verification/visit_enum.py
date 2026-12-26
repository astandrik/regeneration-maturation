"""Independent enumeration of HE-04 at the reference three-pixel convention.
Uses no optimization modules. Counts marginal tables, never likelihoods.
"""
from pathlib import Path
from decimal import Decimal as Q
from datetime import date, timedelta
from itertools import product
from collections import Counter
from fractions import Fraction as F
from bisect import bisect_left
from math import prod
import csv

BASE=Path(__file__).resolve().parents[1]
READ=(date(2025,1,29), 181,700)
GRID=tuple(i for i in range(176,701)
           if (READ[0]+timedelta(days=i)).isoweekday() in (2,5))
START=dict(zip(GRID[1:],GRID[:-1]))
MED={'2C':(279,282),'2H':(412,415)}
def load(name):
    with (BASE/name).open()as f:return list(csv.DictReader(f))

def menus(g):
    b={k:[{d for d in GRID if 181<=d<=700} for _ in range(16)]for k in 'MD'}
    for r in load('inputs/reference.csv'):
        if r['series']!=g or r['reading']=='covered':continue
        j='D' if r['kind']=='T'else 'M'
        x=Q(r['day']);tol=1+Q(r['days_per_px'])*(5 if r['reading']in ('edge','thin','first')else 3)
        assert r['reading']!='edge'
        b[j][int(r['rank'])-1]&={s for s in GRID if abs(s-x)<=tol}
    return b

def lists(slots,med):
    for v in product(*(sorted(a) for a in slots)):
        if v[7]+v[8]==2*med and sorted(v)==list(v):
            yield v

def strict_match(m,d):
    # Greedy consumption by death time. Never assign nonpositive durations.
    pool=list(m)
    for t in d:
        # The latest eligible candidate can be consumed safely because
        # any unused earlier candidate is eligible at every later step.
        j=bisect_left(pool,t)
        if not j:return False
        pool.pop(j-1)
    return True

def generate(g):
    spec=menus(g);a,b=MED[g]
    mat=list(lists(spec['M'],a))
    deaths=list(lists(spec['D'],b))
    stats=[]
    for m,d in product(mat,deaths):
        if not strict_match(m,d):continue
        assert all(START[t]>=k for k,t in zip(m,d))
        # Arm sufficient statistics for independent intervals.
        stats.append(dict(m=sum(m),d=sum(d),l=sum(START[x]for x in m),r=sum(START[x]for x in d),
                          ms=sum(x-START[x]==3 for x in m),ds=sum(x-START[x]==3 for x in d)))
    print(g,len(mat),'maturation lists x',len(deaths),'death lists ->',len(stats),'restricted tables')
    return stats

def count_intervals(h,c):
    # Work in sums rather than means until the last step.
    ds,dt=h['r']-c['d'],h['d']-c['r']
    ms,mt=h['l']-c['m'],h['m']-c['l']
    return ds,dt,ms,mt

def required(small,n,diam):
    # Leave as many dates as possible unmeasured using 3 or 4 day lengths.
    k=0
    while 3*min(small,k)+4*max(0,k-small)<=16*diam and k<=n:
        k+=1
    return n+1-k

def enumerate_all():
    C,H=generate('2C'),generate('2H')
    assert (len(C),len(H))==(288,60)
    vals={}; budgets={}
    n=0
    for h,c in product(H,C):
        n+=1
        a,b,l,u=count_intervals(h,c)
        pts={'free':(F(a-u,16),F(b-l,16)),
             'Tmid':(F(a+b-2*u,32),F(a+b-2*l,32)),
             'Mmid':(F(2*a-l-u,32),F(2*b-l-u,32))}
        for k,(low,high) in pts.items():
            assert low<0<high
            vals.setdefault(k,[]).append((low,high))
        # Given one compatible pair of lists, a *single* common center can
        # support two separate perturbations: holding M fixed or holding D fixed.
        low=max(a,l)
        high=min(b,u)
        assert high-low>=80
        mid=F(high+low,2)
        assert all(a<mid+32*s<b and l<mid+32*s<u for s in [-1,0,1])
        vals.setdefault('first',[]).append((F(h['d']-c['d']-h['m']+c['m'],16),
                                            F(high-low,32)))
        for k,small,total in [('T',h['ms']+c['ms'],32),('M',h['ds']+c['ds'],32),
                          ('neither',h['ms']+c['ms']+h['ds']+c['ds'],64)]:
            assert 4*total-small=={'T':u-l,'M':b-a,'neither':b-a+u-l}[k]
            for diam in [1,2,4]:
                budgets.setdefault((k,diam),set()).add(required(small,total,diam))
        # Recover the strictly open radii WITHOUT a common baseline using
        # intersection of two interval families for each target separately.
        for k,lo,hi,inner in [('T',a,b,u-l),('M',l,u,b-a)]:
            rad=min(F(b-l),F(u-a),F(inner,2))
            vals.setdefault('radius'+k,[]).append(rad/16)
    assert n==17280
    r,=[q for q in load('results/ledgers.csv') if q['mode']=='primary3']
    assert int(r['pairs'])==n
    for k in ('free','Tmid','Mmid'):
        x,y=zip(*vals[k])
        assert (max(x),min(y),min(x),max(y))==tuple(
              F(r[k+'_'+j])for j in ('core_L','core_U','hull_L','hull_U'))
    assert min(vals['radiusT'])==F(55,16)==F(r['fix_T_slack'])
    assert min(vals['radiusM'])==F(53,16)==F(r['fix_M_slack'])
    first,ran=zip(*vals['first'])
    assert min(first)==F(-35,16) and max(first)==1 and min(ran)==F(5,2)
    for q in load('results/precision.csv'):
        if q['case']!='base3':continue
        vv=budgets[q['fixed'],int(q['goal'])]
        assert (min(vv),max(vv))==(int(q['min_reveals']),int(q['max_reveals']))
    print('PASS independent enumeration',n,'pairs, common center supremum',min(ran))
    print('PASS midpoint/clock scenarios and 9 date budgets',
          [sorted(budgets['neither',d])for d in [1,2,4]])

if __name__=='__main__':
    enumerate_all()

