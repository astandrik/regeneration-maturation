"""Control checks of state-day indexing and compatible weekday pairs."""
from fractions import Fraction as F
from itertools import combinations
from collections import defaultdict
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'code'))
from calendar_check import weekday
from stages import clocks,intervals,middle,Empty,MED
from symbols import both

def optimal(g,delta):
    bands=intervals(g)
    for k in ('U','R'):
        bands[k]=[(max(181,l+delta),min(700,r+delta)) for l,r in bands[k]]
    vals=[]
    d=1 if g=='1H' else -1
    for case in middle(bands,g):
        try:
            model=clocks(g,case,d=4)
        except Empty:
            continue
        x,y=model.support(-d,d,365,cert=(z:={}))
        vals.append(((y-x)*d,z['history']))
    amount,wit=max(vals)
    if g=='1C':
        contributions=[r for r in wit if r[3]<365 and r[3]<r[4]]
        assert [tuple(r[1:])for r in contributions]==[(307+delta,328,307+delta,324)]
    return amount*d

def weekday_test(g,w,pair):
    counts={(0,0):1}
    for i in range(16):
        m0=max(w[k][i][0]for k in 'UMR')
        m1=min(w[k][i][1]for k in 'UMR')
        d0,d1=w['T'][i]
        z=defaultdict(int)
        for m in range(m0,m1+1):
            if weekday(g,m) not in pair:continue
            for d in range(max(d0,m+1),d1+1):
                if weekday(g,d) not in pair:continue
                for (a,b),n in counts.items():
                    if a>m or b>d:continue
                    if i==8 and (a+m!=2*MED[g][1] or b+d!=2*MED[g][0]):continue
                    z[m,d]+=n
        counts=z
        if not counts:
            return 0
    return sum(counts.values())

if __name__=='__main__':
    for offset in (-1,0,1):
        h=optimal('1H',offset)
        c=optimal('1C',offset)
        assert (h,c)==(5-offset,17-offset)
        # Increase only the long record's death lag from 4 to L.
        assert F(h,36)<F(21-offset-15,38) and F(h,36)>F(21-offset-16,38)
        print('PASS S1 day offset',offset,'H upper / C lower',h,c,'L=15 negative, L=16 positive')
    for source,target in [(intervals,[288,60]),(both,[32,12])]:
        fits=[]
        windows={g:source(g)for g in ('2C','2H')}
        for pair in combinations(range(7),2):
            counts=[weekday_test(g,w,pair) for g,w in windows.items()]
            if min(counts)>0:
                fits.append((pair,counts))
        assert fits==[((1,4),target)]
        print('PASS 21 possible pairs of recurring weekdays',fits)
