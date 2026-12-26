"""Check observed margins, onset and omission witnesses without running the optimizer."""
from fractions import Fraction as F
from certify import check_history,BASE,read
import json

def confirm(z,case):
    d=int(z['max_lag'])
    for group in ['H','C']:
        hist=case[group]
        check_history('1'+group,hist,have_median=True,actual_delay=d)
        days=sum(min(365,t)-min(365,j) for _,_,_,j,t in hist)
        assert days==int(z[group])
    h,c=int(z['H']),int(z['C'])
    v=F(h,36)-F(c,38)
    assert v==F(z['upper'])<0
    slots=case['four_day_slots']
    k=int(z['first_count'])
    assert len(set(slots))==len(slots)==k
    for i in slots:
        status,_,_,j,t=case['H'][i]
        assert status==0 and j==t and 182<=t-4<t<=365
    assert v+F(4*(k-1),36)==F(z['one_fewer'])<0
    assert v+F(4*k,36)==F(z['at_count'])>0
    m=int(z['first_days'])
    assert 182+m<=365
    assert F(h+m-1,37)-F(c,38)==F(z['one_day_less'])<0
    assert F(h+m,37)-F(c,38)==F(z['at_days'])>0

if __name__=='__main__':
    cases=json.loads((BASE/'certificates/sign_stress.json').read_text())
    table=read(BASE/'results/sign_stress.csv')
    assert [int(q['max_lag']) for q in table]==list(range(5))
    for q in table:
        confirm(q,cases[q['max_lag']])
    print('PASS 10 HE-02 paths and first strict changes of sign')
