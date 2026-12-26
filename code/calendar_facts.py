"""Calendar witnesses and all-marginal-set limits, based on ordered rank paths."""
from fractions import Fraction as F
from itertools import product
import csv,json
from calendar_check import prior,visit
from expanded import hull
from stages import intervals,ROOT,write,read,MED
from reversal import common_bands,check
from ledgers import extreme

def report():
    rows=[]
    def inspect(mode,g,b):
        n,z=extreme(g,b)
        a,d,u,v=z[6][0]//2,-z[9][0]//2,-z[3][0]//2,-z[5][0]//2
        assert 0<=a<=d and u>=48 and v>=48
        rows.append(dict(mode=mode,arm=g,lists=n,max_low=a,min_high=d,min_M=u,min_D=v))
        return z
    witness=[]
    for name,spec in [('primary3',lambda g:intervals(g)),('hull3',lambda g:hull(g,3)),
                      ('common6',lambda g:common_bands(g,6))]:
        for g in ('2C','2H'):
            b=spec(g)
            z=inspect(name,g,b)
            if name=='common6':
                idx=6 if g=='2C'else 9
                val,w=z[idx]
                check(g,w,[b])
                assert abs(val)==224
                for rank,(m,t)in enumerate(w,1):
                    witness.append(dict(arm=g,rank=rank,obs_M=m,obs_T=t,
                                        prev_M=prior(m),prev_T=prior(t)))
    write(ROOT/'results/clock_limits.csv',rows)
    write(ROOT/'certificates/adverse.csv',witness)
    fixed=read(ROOT/'certificates/visits.csv')
    counter=[(int(q['recorded_M']),int(q['recorded_D']))for q in fixed if q['group']=='2H']
    assert counter[9]==(419,426)
    counter[9]=(419,429)
    check('2H',counter,[intervals('2H')])
    assert prior(429)-419==7
    print('PASS common clocks, aggregate restrictions and adverse visit certificates')
if __name__=='__main__':report()

