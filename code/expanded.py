"""Outer windows from four calibrated readings, including conflicts.

Take the coordinatewise hull *before* enforcing joint order and calendar.
This contains each of the four systems and permits mixed calibrations.
A negative signed slack means the corresponding common guarantee fails.
"""
from fractions import Fraction as F
from stages import ROOT,intervals,write,read
from ledgers import analyze
from reversal import SCHEMES
from precision import patterns,budget
import json
from statistics import median

def hull(g,px):
    bank=[intervals(g,px,file=f,axis=a)for f,a in SCHEMES]
    return {k:[(min(p[0]for p in y),max(p[1]for p in y))for y in zip(*(b[k]for b in bank))]
            for k in 'TUMR'}

def targets(name,boxes):
    # Calculate the nine relevant extrema with the same generic network.
    row=analyze(name,boxes,{})
    nC,nH=row['nC'],row['nH']
    stats={g:patterns(g,b)for g,b in boxes.items()}
    assert (sum(stats['2C'].values()),sum(stats['2H'].values()))==(nC,nH)
    n3_lo=sum(min(map(sum,b))for b in stats.values())
    n3_hi=sum(max(map(sum,b))for b in stats.values())
    a,b,u,v=-row['free_core_L'],row['free_core_U'],row['min_WM'],row['min_WD']
    radius=min(a,b,u,v)/2
    rec=dict(mode=name,nC=nC,nH=nH,pairs=nC*nH,left_tail=a,right_tail=b,
             width_M=u,width_D=v,center_slack=radius,
             fix_D_slack=min(a,b,u/2),fix_M_slack=min(a,b,v/2),
             min_short=n3_lo,max_short=n3_hi)
    for delta in [F(1,2),1,2]:
        key={F(1,2):'half',1:'one',2:'two'}[delta]
        ok=min(a,b)>delta
        rec['min_queries_'+key]=budget(64,n3_hi,2*delta)if ok else ''
        rec['max_queries_'+key]=budget(64,n3_lo,2*delta)if ok else ''
    return rec

def main():
    rows=[]
    for px in [2,3,4,5]:
        for label,get in [('primary',intervals),('hull',hull)]:
            rows.append(targets(label+str(px),{g:get(g,px)for g in ('2C','2H')}))
    write(ROOT/'results/expanded.csv',rows)
    print('PASS',len(rows),'window combinations, signed margins and reveal budgets')
if __name__=='__main__':main()

