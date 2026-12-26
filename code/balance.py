"""Robustness after revealing one entire type of exact event age.

Restrict the difference of arm mean lags of the revealed event to [-h,h],
0 <= h < 3. There is no constraint on mean lag differences of the other type.
All four signed constants are attained on recorded tables. Actual ages in
the remaining intervals attain only the interiors.
"""
from fractions import Fraction as F
from stages import ROOT,write,intervals
from ledgers import extreme
from expanded import hull
from calendar_check import prior

def calculate():
    rows=[]
    evidence=[]
    for name,read in [('reference',intervals),('widened',hull)]:
        stats={}
        for g in ('H','C'):
            n,paths=extreme('2'+g,read('2'+g,3))
            assert n>0
            # S, S-V and S+U have doubled signed extrema in the rank DP.
            index={'Smax':0,'Smin':1,'lowmax':6,'highmin':9}
            stats[g]={}
            for k,i in index.items():
                value,seq=paths[i]
                value=F(value*(-1 if i%2 else 1),2)
                stats[g][k]=value
                for j,(b,d) in enumerate(seq,1):
                    evidence.append(dict(bands=name,arm=g,key=k,value=value,rank=j,
                                         a=prior(b),b=b,c=prior(d),d=d))
        H,C=stats['H'],stats['C']
        for held,p,q in [('D','highmin','Smax'),('M','Smin','lowmax')]:
            # At zero imbalance in the held dates, every possible choice
            # allows open endpoints strictly inside (-left, right).
            right=(H[p]-C[q])/16
            left=(C[p]-H[q])/16
            rows.append(dict(bands=name,held=held,left=left,right=right,slack=min(left,right),
                             recorded_min=(H['Smin']-C['Smax'])/16,recorded_max=(H['Smax']-C['Smin'])/16))
    write(ROOT/'results/balance.csv',rows)
    write(ROOT/'certificates/balance.csv',evidence)
    return rows

if __name__=='__main__':
    for row in calculate():
        print('PASS',row)
