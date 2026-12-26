"""Sharp worst-case information in a disclosed paired visit table.

All quantities are exact. A 'table' counted here consists of the ordered
marginal lists in each arm. Pairing labels are not counted as new tables.
"""
import json
from itertools import product
from fractions import Fraction as F
from stages import ROOT,read,write
from precision import budget

def cdf(known):
    return [r for r in read(ROOT/'results/ledgers.csv') if r['mode']==known][0]

def extrema_summary():
    for t in read(ROOT/'results/ledgers.csv'):
        h=lambda k:F(t[k])
        LM=-h('free_core_L')
        LT=h('free_core_U')
        M=h('min_WM');D=h('min_WD')
        center=min(LM,LT,M,D)/2
        death=min(LM,LT,M/2)
        maturation=min(LM,LT,D/2)
        assert h('fix_T_slack')==death and h('fix_M_slack')==maturation
        yield dict(mode=t['mode'],nC=t['nC'],nH=t['nH'],pairs=t['pairs'],
                   minPup=LT,minNegPlo=LM,minWM=M,minWD=D,
                   same_center=center,fixed_death=death,fixed_maturation=maturation,
                   radius_one= int(center>1),radius_two=int(center>2))

def inspect():
    """Check extrema using the signed forms of the retained witnesses."""
    from datetime import date,timedelta
    from statistics import median
    from stages import intervals,MED
    from reversal import common_bands
    tab=json.loads((ROOT/'certificates/ledger_paths.json').read_text())
    def wk(d):return (date(2025,1,29)+timedelta(days=d)).weekday()
    for mode,sides in tab.items():
        for c,paths in sides.items():
            arm='2'+c
            locks=common_bands(arm,6)if mode=='common6'else intervals(arm,int(mode[7:]))
            for i,(v,tuples)in enumerate(paths):
                assert len(tuples)==16
                m,d=map(list,zip(*tuples))
                assert m==sorted(m) and d==sorted(d)
                assert (median(d),median(m))==MED[arm]
                assert all(wk(x) in [1,4]for x in m+d)
                assert all(x<y for x,y in tuples)
                for key,lst in locks.items():
                    seq=d if key=='T'else m
                    assert all(a<=x<=b for x,(a,b)in zip(seq,lst,strict=True))
                mid=sum(d)-sum(m)
                dt=sum(3 if wk(x)==4 else 4 for x in d)
                dm=sum(3 if wk(x)==4 else 4 for x in m)
                half=2*mid
                entries=(half,2*dm,2*dt,half-2*dt,half+2*dm,half-dt,
                         half+2*dm-dt,half-2*dt+dm,half+dm)
                assert v==(-1 if i%2 else 1)*entries[i//2]
    print('PASS',sum(len(y)for x in tab.values()for y in x.values()),'attaining marginal-list certificates')

def interior(a,b,goal):
    # Move all coordinates the same normalized distance into their intervals,
    # reversing that normalized position for the negative arm.
    assert a<goal<b
    return (goal-a)/(b-a)

def mean(lst):return sum(lst)/len(lst)
def pair_bounds(data,key):
    lh,uh=[],[]; lc,uc=[],[]
    for v in data:
        lo,hi=(lh,uh) if v['arm']=='2H' else (lc,uc)
        lo.append(int(v['prev_'+key]))
        hi.append(int(v['obs_'+key]))
    assert list(map(len,(lh,uh,lc,uc)))==[16]*4
    return F(sum(lh)-sum(uc),16),F(sum(uh)-sum(lc),16)

def construct(data):
    # Same baseline of exact death AND maturation dates can be perturbed
    # along either axis. Per-event bounds are used, not a distributional model.
    d0,d1=pair_bounds(data,'T')
    m0,m1=pair_bounds(data,'M')
    z=(max(d0,m0)+min(d1,m1))/2
    assert min(d1-z,z-d0,m1-z,z-m0)>2
    examples=[]
    for key,dd,dm in [('center',0,0),('keepD_low',0,2),('keepD_high',0,-2),
                      ('keepM_low',-2,0),('keepM_high',2,0)]:
        actual=[]
        td=interior(d0,d1,z+dd);tm=interior(m0,m1,z+dm)
        for v in data:
            def date_of(k,t):
                a=int(v['prev_'+k]);b=int(v['obs_'+k])
                y=a+(b-a)*(t if v['arm']=='2H'else 1-t)
                assert a<y<b
                return y
            x=date_of('M',tm);y=date_of('T',td)
            assert x<y
            actual.append((v['arm'],x,y))
            examples.append(dict(state=key,arm=v['arm'],rank=v['rank'],M=x,D=y,post=y-x))
        def contrast(j):
            return mean([r[j]for r in actual if r[0]=='2H'])-mean([r[j]for r in actual if r[0]=='2C'])
        assert contrast(1)==z+dm and contrast(2)==z+dd and contrast(2)-contrast(1)==dd-dm
    return examples

def targets(r):
    n=64; mins=int(r['fewest_short']);maxs=int(r['most_short'])
    for delta in [F(1,4),F(1,2),F(1),F(2),F(3),F(4)]:
        yield dict(delta=delta,min_3day=mins,max_3day=maxs,
            fewest=budget(n,maxs,2*delta),most=budget(n,mins,2*delta),
            if_equal_width_3=budget(n,n,2*delta),if_equal_width_4=budget(n,0,2*delta))
def main():
    inspect()
    e=list(extrema_summary())
    write(ROOT/'results/robust_center.csv',e)
    d=next(z for z in e if z['mode']=='primary3')
    print('Primary three-pixel bounds',d)
    assert d['same_center']==F(5,2)
    data=[x for x in read(ROOT/'certificates/reversal.csv') if x['scenario']=='base3']
    write(ROOT/'certificates/common_center.csv',construct(data))
    t=next(q for q in read(ROOT/'results/precision.csv')if q['case']=='base3'and q['fixed']=='neither')
    assert min(d['minPup'],d['minNegPlo'])>4
    write(ROOT/'results/queries.csv',list(targets(t)))
    print('PASS joint center and budgets for recorded tables')

if __name__=='__main__':main()

