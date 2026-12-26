"""Verify both the lower-bound premises and the histories attaining every bound."""
from fractions import Fraction as F
from math import ceil,floor
from itertools import product
from statistics import median
from daily import rows,ROOT,SAMPLE
from release_check import data
import json

def read_limits(g,rule):
    if rule in ['reference','independent']:
        return data(g,rule)
    v=data(g,'reference')
    for r in rows('inputs/reference.csv'):
        if r['series']!=g or r['kind'] not in ('R','U'):
            continue
        # Use original calibrated pixels and exact tick intervals for HE-02.
        x0,x1,d0,d1=((8071,13541,150,450) if g=='1C' else (15530,19930,200,600))
        x=10*F(r['px'])+5*int(rule=='center')
        offset=int(rule=='later')-int(rule=='earlier')
        delta=10*(5 if r['reading']=='edge' else 3)
        def age(z):return d0+F((z-x0)*(d1-d0),x1-x0)+offset
        lo=ceil(age(x-delta)-1)
        hi=floor(age(x+delta)+1) if r['reading']!='edge' else 700
        v[r['kind']][int(r['rank'])-1]=lo,hi
    return v

def main():
    raw=json.loads((ROOT/'certificates/tie_cost.json').read_text())
    observed=rows('results/tie_cost.csv')
    cases={(v['rule'],int(v['gap']),int(v['L'])):v for v in observed}
    assert len(cases)==len(observed)==180
    for rule in ('reference','independent','center','earlier','later'):
        h,c=(read_limits('1'+g,rule) for g in 'HC')
        a=c['R'][20][1]
        b=c['U'][27][1]
        d=c['T'][27][0]
        assert a<=b<min(d,c['R'][21][0])
        assert d<=365 and c['R'][24][1]<365 and h['R'][1][0]>=369
        for f in (0,1):
            info=raw[rule+'/'+str(f)]
            for L in range(4,22):
                z=cases[rule,f,L]
                upperH=369-h['R'][0][0]
                lowerC=max(d-a-L,f)+24*f
                price=F(upperH,36)-F(lowerC,38)
                assert (F(z['upper']),int(z['forced']),int(z['other']))==(price,d-a,24)
                assert (price>0)==(f==0 and L>=(17 if rule=='center' else 16))
                for side,limits,goal in [('H',h,upperH),('C',c,lowerC)]:
                    sample=[y.copy() for y in info[side]]
                    if side=='C':
                        marked=sample[info['index']]
                        assert marked[:4]==[1,a,d,a]
                        marked[4]=int(z['death'])
                        assert sum(s[0] and s[3]<=364 for s in sample)==25
                        assert all(s[4]-s[3]==f for i,s in enumerate(sample)
                                   if i!=info['index'] and s[0] and s[3]<=364)
                    n,m,dt,mt=SAMPLE['1'+side]
                    assert int(z[side])==goal and len(sample)==n and sum(y[0] for y in sample)==m
                    for i,(mark,u,v,j,t) in enumerate(sample):
                        exc=(side=='C' and i==info['index'])
                        assert 181<=u<=v<=700 and 181<=j<=t<=700
                        assert 0<=u-j<=4 and 0<=v-t<=(L if exc else 4)
                        assert (mark==0 and u==v and j==t) or (mark==1 and j+f<=t)
                    for k in 'UTMR':
                        age=sorted(y[2 if k=='T' else 1] for y in sample if y[0] or k in 'UT')
                        if k in 'TM':
                            assert 2*median(age)==(dt if k=='T' else mt)
                        assert all(l<=value<=r for value,(l,r) in zip(age,limits[k],strict=True))
                    assert sum(min(y[4],365)-min(y[3],365) for y in sample)==goal
    print('PASS 180 upper bounds, 360 complete histories, integer ties, one-day floors and pixel shifts')

if __name__=='__main__':
    main()
