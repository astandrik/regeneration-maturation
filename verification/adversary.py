"""Independent algebraic and small decision-tree checks. No optimizer imports."""
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations_with_replacement as comb,combinations,product
from functools import lru_cache
import csv,math,json
ROOT=Path(__file__).resolve().parents[1]

def read(file):
    with (ROOT/file).open()as f:return list(csv.DictReader(f))

def halfopen_cases():
    checks=0
    for x,y in product(comb(range(-4,6),2),repeat=2):
        l,h=x;a,b=y
        if h<=l or b<=a:continue
        for r in (F(1,2),F(1),F(3,2),F(2),F(5,2)):
            z=[F(p,4) for p in range(-16,21)]
            common=any(l<t-r<=t+r<h and a<t-r<=t+r<b for t in z)
            fixed=any(l<t<h and a<t-r<=t+r<b for t in z)
            assert common==(2*r<min(h-l,b-a,h-a,b-l))
            assert fixed==(2*r<b-a and r<min(h-a,b-l))
            checks+=1
    return checks

def control_game():
    # For an interval of width w use a fine mesh of INTERIOR points.
    # Finite trees can require fewer queries than the continuous answer.
    # Equality therefore supplies a lower bound against any adaptive policy.
    from itertools import permutations
    runs=0
    @lru_cache(maxsize=None)
    def solve(menu,base,delta):
        if not menu:return 0
        if base+sum(x[0]for x in menu)>-delta or base+sum(x[-1]for x in menu)<delta:
            return 0
        c=len(menu)
        for i,values in enumerate(menu):
            rest=menu[:i]+menu[i+1:]
            best=0
            for value in values:
                best=max(best,solve(rest,base+value,delta))
                if 1+best>=c:break
            c=min(c,1+best)
        return c

    for n in range(1,6):
        step=2*n+2
        for widths in comb(range(1,4),n):
            menu=tuple(tuple(range(1,j*step))for j in widths)
            for lo in range(-sum(widths)+1,0):
                for r in (1,2):
                    if not lo< -r<r<lo+sum(widths):continue
                    need=next(i for i in range(n+1) if sum(widths[:n-i])<=2*r)
                    result=solve(menu,lo*step,r*step)
                    assert result==need,(widths,lo,r,result,need)
                    runs+=1
    # Open-end sharpness: under fully closed input intervals the same
    # equality permits both signs. This two-coordinate example requires 2.
    assert solve(((0,1,2),(0,1,2)),-2,1)==2
    assert solve(((1,2,3),(1,2,3)),-4,2)==1
    return runs

def center():
    assignments=read('certificates/common_center.csv')
    v=[r for r in read('certificates/reversal.csv') if r['scenario']=='base3']
    states={}
    for state,sign in [('center',0),('keepD_low',-2),('keepD_high',2),('keepM_low',-2),('keepM_high',2)]:
        pair=[q for q in assignments if q['state']==state]
        assert len(pair)==len(v)==32
        for q,r in zip(pair,v):
            assert q['arm']==r['arm']and q['rank']==r['rank']
            assert int(r['prev_M'])<F(q['M'])<int(r['obs_M'])<=int(r['prev_T'])<F(q['D'])<int(r['obs_T'])
            assert F(q['post'])==F(q['D'])-F(q['M'])
        assert sum((1 if q['arm']=='2H'else -1)*F(q['post'])for q in pair)==16*sign
        states[state]=pair
    for k in 'DM':
        for s in ('low','high'):
            a=states['keep'+k+'_'+s];z=states['center']
            assert [q[k]for q in a]==[q[k]for q in z]
            assert [q['M'if k=='D'else 'D']for q in a]!=[q['M'if k=='D'else 'D']for q in z]
    print('PASS central vector, all four perturbations, 160 labeled rows')

def query_checks():
    for row in read('results/queries.csv'):
        d=F(row['delta'])
        n=int(row['min_3day']);m=int(row['max_3day'])
        def optimal(x):
            # Minimum number disclosed over all possible compositions of the
            # measured subset. Leaves total unobserved width <=2*delta.
            return min(a+b for a in range(x+1)for b in range(65-x)
                       if 3*(x-a)+4*(64-x-b)<=32*d)
        vals=[optimal(i) for i in range(n,m+1)]
        assert (min(vals),max(vals))==(int(row['fewest']),int(row['most']))
    print('PASS integer allocation budgets, exact weak separation with half-open dates')

if __name__=='__main__':
    center()
    print('PASS rational interval cells',halfopen_cases())
    print('PASS optimal adaptive trees on interior meshes',control_game())
    query_checks()

