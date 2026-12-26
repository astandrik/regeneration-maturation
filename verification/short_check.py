"""Check the long interval from six coordinate inequalities, without any flow code."""
from fractions import Fraction as F
from math import floor,ceil
from pathlib import Path
from statistics import median
import csv,json
BASE=Path(__file__).resolve().parents[1]

def rows(f):
    with (BASE/f).open()as z:
        return list(csv.DictReader(z))

def ranks(name,px):
    bank={}
    for s in (['reference'] if name=='reference' else ['reference','second']):
        for z in rows('inputs/'+s+'.csv'):
            if z['series'][0]!='1':
                continue
            flag=z['reading']
            if flag=='covered':
                l,r=181,700
            else:
                a,b=F(z['day']),F(z['days_per_px'])
                d=1+(px+2*int(flag in ['first','thin','edge']))*b
                l,r=max(181,ceil(a-d)),min(700,floor(a+d)) if flag!='edge' else 700
            i=(z['series'][-1],z['kind'],int(z['rank']))
            lo,hi=bank.get(i,(701,0))
            bank[i]=min(lo,l),max(hi,r)
    return bank

def main():
    stories=json.loads((BASE/'certificates/short_proof.json').read_text())
    assert len(stories)==12
    for case in rows('results/short_proof.csv'):
        name=case['bands']
        px,lag=int(case['px']),int(case['delay'])
        b=ranks(name,px)
        end=b['C','T',28][0]
        early=b['C','U',28][1]
        start=b['C','R',21][1]
        following=b['C','R',22][0]
        onset=b['H','R',1][0]
        next_h=b['H','R',2][0]
        assert [int(case[s]) for s in ('C_M21_hi','C_U28_hi','C_M22_lo','C_D28_lo','H_M1_lo','H_M2_lo')]==[
            start,early,following,end,onset,next_h]
        assert start<early<min(end,following) and end<=365 and next_h-lag>365
        must=end-lag-start
        limit=365+lag-onset
        assert must==int(case['least_longest'])==int(case['C_lower'])
        assert limit==int(case['H_upper'])
        assert F(limit,36)-F(must,38)==F(case['direct_bound'])
        sample=stories[f'{name}/{px}/{lag}']
        assert len(sample)==38 and sum(x[0] for x in sample)==29
        for mature,x,y,u,v in sample:
            assert 181<=u<=v<=700 and 181<=x<=y<=700
            assert u<=x<=u+lag and v<=y<=v+lag
            assert mature==1 or (x==y and u==v and mature==0)
        for k in 'TUMR':
            ages=sorted(x[2 if k=='T' else 1] for x in sample if x[0] or k in 'TU')
            if k in 'TM':
                assert median(ages)==291
            for i,v in enumerate(ages,1):
                a,d=b['C',k,i]
                assert a<=v<=d
        # A compatible construction attaining the necessary lower bound.
        assert max(x[4]-x[3] for x in sample)==must
        assert any(z[0] and z[1]<=start and z[2]>=end and z[4]-z[3]==must for z in sample)
    print('PASS six-rank lower bounds, matching upper witnesses, 12 scenarios')

if __name__=='__main__':
    main()
