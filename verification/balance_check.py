"""Validate the sharp fixed-delay examples without importing the analysis model."""
from fractions import Fraction as F
from datetime import date,timedelta
from statistics import median
from itertools import product
from visit_enum import generate, load, START, MED, count_intervals

def compatible(g):
    bands={(k,i):[] for k in ['M','T'] for i in range(1,17)}
    for name,method in [('reference','base'),('second','base'),('reference','outer'),('reference','piece')]:
        for r in load('inputs/'+name+'.csv'):
            if r['series']!=g:
                continue
            k='T' if r['kind']=='T' else 'M'
            v=(k,int(r['rank']))
            if r['reading']=='covered':
                bounds=(181,700)
            else:
                d,w,x=map(F,(r['day'],r['days_per_px'],r['px']))
                if k=='T' and method=='outer':
                    w=F(200,280)
                    d=300+(x-F(467,2))*w
                if k=='T' and method=='piece' and x>F(737,2):
                    w=F(100,145)
                    d=400+(x-F(737,2))*w
                width=1+w*(5 if r['reading'] in ('first','thin','edge') else 3)
                bounds=(d-width,d+width if r['reading']!='edge' else 700)
            bands[v].append((r['kind'],bounds))
    def test(k,i,t,wide):
        data=bands[k,i]
        for stream in ('T' if k=='T' else 'UMR'):
            grid=[b for key,b in data if key==stream]
            assert len(grid)==4
            if not wide:
                grid=grid[:1]
            assert min(a for a,b in grid)<=t<=max(b for a,b in grid)
    return test

def witnesses():
    data=load('certificates/balance.csv')
    assert len(data)==256
    summary={}
    for arm,model in product('CH',['reference','widened']):
        g='2'+arm
        check=compatible(g)
        for key in ('Smin','Smax','highmin','lowmax'):
            rows=[r for r in data if (r['arm'],r['bands'],r['key'])==(arm,model,key)]
            assert [int(r['rank']) for r in rows]==list(range(1,17))
            A,B,C,D=[[int(r[k]) for r in rows] for k in 'abcd']
            assert B==sorted(B) and D==sorted(D) and (median(B),median(D))==MED[g]
            for i,(a,b,c,d) in enumerate(zip(A,B,C,D,strict=True),1):
                check('M',i,b,model=='widened')
                check('T',i,d,model=='widened')
                assert START[b]==a and START[d]==c and a<b<=c<d
            expected=sum(C if key=='lowmax' else D)-sum(A if key=='highmin' else B)
            assert all(F(r['value'])==expected for r in rows)
            summary[model,arm,key]=expected
    for r in load('results/balance.csv'):
        m=r['bands']
        a,b=('Smin','lowmax') if r['held']=='M' else ('highmin','Smax')
        for side,o,s in [('left','C','H'),('right','H','C')]:
            assert summary[m,o,a]-summary[m,s,b]==16*F(r[side])
        assert min(F(r[k]) for k in ('left','right'))==F(r['slack'])
    print('PASS 256 ranked witness rows and 8 attained signed bounds')

def any_clock():
    H,C=generate('2H'),generate('2C')
    margins={'M':[], 'D':[]}
    for h,c in product(H,C):
        a,b,u,v=count_intervals(h,c)
        # Intervals for the unknown clock with its true timeline unobserved,
        # when the held clock matches its recorded mean contrast.
        dx=h['d']-c['d']
        mx=h['m']-c['m']
        margins['D'].append((v-dx,dx-u))
        margins['M'].append((mx-a,b-mx))
    for clock,expected in [('D',(38,25)),('M',(36,20))]:
        assert tuple(map(min,zip(*margins[clock])))==expected
        # Apply the two adverse exact imbalances. Equality is a failure.
        for e in range(0,28):
            for r in (0,16,24):
                got=all(left>e+r and right>e+r for left,right in margins[clock])
                assert got==(r+e<min(expected))
    print('PASS reference 17280 combinations, exact imbalances, sharp endpoint controls')

if __name__=='__main__':
    witnesses()
    any_clock()
