"""Independent integer check of the HE-04 assignment calculation.

Observed ranks are handled by two direct order sweeps, using that every worm
in this series was counted as a maturer. No graph or swap code is imported.
For each pair of lists, count all fixed-size selections on the pooled multiset.
"""
from pathlib import Path
import csv,sys,math,itertools,statistics,json
from fractions import Fraction as F
from functools import lru_cache
from bisect import bisect_left
from datetime import date
BASE=Path(__file__).resolve().parents[1]
PREPRINT=(date(2026,11,18)-date(2025,1,29)).days

def records(p):
    with (BASE/p).open()as f:return list(csv.DictReader(f))

def windows(group,rad,table,scale):
    limits={k:[(181,700)]*16 for k in 'JT'}
    for x in records('inputs/'+table+'.csv'):
        if x['series']!=group or x['reading']=='covered':continue
        c='T'if x['kind']=='T'else'J'
        v,rate=F(x['day']),F(x['days_per_px'])
        coord=F(x['px'])
        if c=='T'and scale=='piecewise'and coord>F('368.5'):
            rate=F(100,145);v=400+rate*(coord-F('368.5'))
        if c=='T'and scale=='outer':
            rate=F(200,280);v=300+rate*(coord-F('233.5'))
        width=1+rate*(rad+(2 if x['reading']in ['first','thin','edge']else 0))
        i=int(x['rank'])-1
        l,r=limits[c][i]
        limits[c][i]=max(l,math.ceil(v-width)),min(r,math.floor(v+width))
    return limits

def choices(g,metric,radius=3,table='reference',scale='base',strict=True):
    med={'2H':{'J':412,'T':415},'2C':{'J':279,'T':282}}[g]
    limits=windows(g,radius,table,scale)
    def splits(k):
        if not strict:return [None]
        a,b=limits[k][7];c,d=limits[k][8];m=med[k]
        return [(u,2*m-u)for u in range(a,min(m,b)+1)if c<=2*m-u<=d]
    res={}
    for jp,tp in itertools.product(splits('J'),splits('T')):
        loc={k:t[:]for k,t in limits.items()}
        if strict:
            for k,v in [('J',jp),('T',tp)]:
                loc[k][7:9]=[(u,u)for u in v]
        j=[None]*16; t=[None]*16
        if g=='2H':
            for i in range(16):
                j[i]=max(loc['J'][i][0],j[i-1]if i else 181)
                t[i]=max(loc['T'][i][0],t[i-1]if i else 181,j[i]+int(strict))
        else:
            for i in reversed(range(16)):
                t[i]=min(loc['T'][i][1],t[i+1]if i<15 else 700)
                j[i]=min(loc['J'][i][1],j[i+1]if i<15 else 700,t[i]-int(strict))
        if all(a<=u<=b for k,lst in [('J',j),('T',t)]for u,(a,b)in zip(lst,loc[k])):
            if strict:
                assert statistics.median(t)==med['T']and statistics.median(j)==med['J']
            res[tuple(j if metric=='J' else t)]=(j,t)
    return res

@lru_cache(maxsize=160)
def pooled(h,c):
    subjects=sorted(h+c)
    # Exact integer coefficients. Work backwards to avoid reusing a subject.
    # Encoding based on seven bytes per coefficient. 2^32 subsets are possible.
    assert len(subjects)==32
    shift=subjects[0]
    counts=[1]+[0]*17
    for n,x in enumerate(subjects,1):
        for r in range(min(n,17),0,-1):
            counts[r]+=counts[r-1] << (56*(x-shift))
    tails={}
    for r in (15,16,17):
        length=(counts[r].bit_length()+55)//56
        b=counts[r].to_bytes(length*7,'little')
        tail=[0]
        for i in range(length-1,-1,-1):
            k=int.from_bytes(b[7*i:7*i+7],'little')
            tail.append(tail[-1]+k)
        assert tail[-1]==math.comb(32,r)
        tails[r]=(r*shift,tail[::-1])
    return tails

def pvalue(h,c,x,y):
    # Summand: old labeled H-subset size and total needed after drawing
    # the possible extra observations from the enlarged pooled population.
    tails=pooled(h,c)
    cutoff=sum(h)+(x or 0)
    n=16+int(x is not None)
    add=[z for z in (x,y)if z is not None]
    total=0
    for k in range(len(add)+1):
        for z in itertools.combinations(add,k):
            origin,row=tails[n-k]
            index=max(0,min(len(row)-1,cutoff-sum(z)-origin))
            total+=row[index]
    return F(total,math.comb(32+len(add),n))

def check():
    assert PREPRINT==658
    vals=records('results/medians.csv')
    tips=records('results/tipping.csv')
    allrows=[];witness=[]
    for strict,delay,key in [(False,0,'base'),(True,0,'med_strict'),(True,4,'med_strict_delay')]:
        for metric in 'TJ':
            H=choices('2H',metric,strict=strict)
            C=choices('2C',metric,strict=strict)
            assert H and C
            def worst(x,y):
                return max((pvalue(tuple(max(181,a-delay)for a in h),c,x,y),h,c)for h in H for c in C)
            for tag,x,y in [('none',None,None),('extra_H',181,None),('extra_C',None,700),
                            ('both',181,700),('one_day',182,699)]:
                p,_,_=worst(x,y)
                target,=[a for a in vals if (a['series'],a['scenario'],a['metric'],a['case'])==('2',key,metric,tag)]
                assert p==F(int(target['numer']),int(target['denom']))
            for t in tips:
                if t['scenario']!=key or t['metric']!=metric:continue
                x=int(t['H_day']);y=int(t['C_first'])if t['C_first']!='none'else 701
                assert worst(x,y-1)[0]==F(t['prev_p'])<F(1,20)
                if y<=700:assert worst(x,y)[0]==F(t['cross_p'])>=F(1,20)
            for x,y in [(181,658),(182,658),(182,659),(182,700),(200,658),(181,500)]:
                w,h,c=worst(x,y)
                allrows.append(dict(scenario=key,metric=metric,extra_H=x,extra_C=y,
                                 p_exact=w,p=float(w),H_vectors=len(H),C_vectors=len(C)))
                if key=='med_strict' and metric=='T' and (x,y) in [(182,658),(182,659)]:
                    for group,(js,ts),z in [('2C',C[c],y),('2H',H[h],x)]:
                        for j,(m,t) in enumerate(zip(js+[z-1],ts+[z]),1):
                            witness.append(dict(extra_H=x,extra_C=y,arm=group,reported=int(j<=16),slot=j,M=m,D=t))
            print('PASS independent HE-04',key,metric,len(H)*len(C),'extreme pairs')
    for file,rs in [('results/date_test.csv',allrows),('certificates/date_test.csv',witness)]:
        with (BASE/file).open('w',newline='')as f:
            wr=csv.DictWriter(f,fieldnames=list(rs[0]),lineterminator='\n')
            wr.writeheader();wr.writerows(rs)
    assert len(witness)==68
    print('PASS pooled counts, 30 maxima and all 30 tipping brackets. Age at posting',PREPRINT)

if __name__=='__main__':check()

