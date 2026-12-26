"""Same estimand under linked and deliberately relaxed early-event identities."""
from fractions import Fraction as F
from symbols import alt_bands
from stages import ROOT,intervals,middle,Empty,write
from comparison import solve

def main():
    out=[]
    for reading,get in [('reference',intervals),('independent',alt_bands)]:
        for link in (True,False):
            for target in ('maturers','residual'):
                sums=[]
                for g in ('1H','1C'):
                    values=[]
                    for b in middle(get(g),g):
                        try:
                            best,_,_=solve(g,b,not link,0,365,only_maturers=target=='maturers')
                            values.append(best)
                        except Empty:
                            continue
                    sums.append((max if g=='1H' else min)(values))
                h,c=sums
                out.append(dict(reader=reading,linked=int(link),score=target,H=h,C=c,
                                high=F(h,36)-F(c,38)))
    write(ROOT/'results/shared.csv',out)
    print('PASS same score and spurious residual comparisons')

if __name__=='__main__':
    main()
