"""Price of an exceptional control date under alternative event-day rules."""
from fractions import Fraction as F
from math import ceil,floor
import json
from stages import ROOT,read,write,intervals,clocks,Empty,middle
from symbols import alt_bands

def windows(group,rule):
    if rule=='independent':
        return alt_bands(group)
    w=intervals(group)
    for row in read(ROOT/'inputs/reference.csv'):
        k=row['kind']
        if row['series']!=group or k not in ('U','R'):
            continue
        idx=int(row['rank'])-1
        scale=F(row['days_per_px'])
        shift={'reference':0,'earlier':-1,'later':1,'center':scale/2}[rule]
        date=F(row['day'])+shift
        edge=row['reading']=='edge'
        r=1+scale*(5 if edge else 3)
        w[k][idx]=(max(181,ceil(date-r)),700 if edge else min(700,floor(date+r)))
    return w

def extreme(group,limits,gap):
    s=1 if group=='1H' else -1
    candidates=[]
    for w in middle(limits,group):
        try:
            a=clocks(group,w,d=4,gap=gap,recorded_gap=0)
        except Empty:
            continue
        j,t=a.support(-s,s,365,cert=(data:={}))
        candidates.append(((t-j)*s,data['history']))
    best,history=max(candidates)
    return s*best,history

def main():
    totals=[]
    checks={}
    for rule in ('reference','independent','center','earlier','later'):
        c,h=[windows(group,rule) for group in ('1C','1H')]
        # Four control ranks force at least one record spanning [a,end].
        a=c['R'][20][1]
        end=c['T'][27][0]
        assert a<=c['U'][27][1]<min(end,c['R'][21][0])
        assert c['R'][24][1]<=343 and end<=365
        assert h['R'][1][0]>369
        for gap in (0,1):
            top,H=extreme('1H',h,gap)
            low,C=extreme('1C',c,gap)
            assert top==369-h['R'][0][0]
            assert low==end-a-4+24*gap
            i,=[k for k,r in enumerate(C) if r[0] and r[3]<=343 and r[4]-r[3]>gap]
            assert tuple(C[i][1:])==(a,end,a,end-4)
            others=[r for k,r in enumerate(C) if k!=i and r[0] and r[3]<365]
            assert len(others)==24 and all(z[4]-z[3]==gap for z in others)
            checks[rule+'/'+str(gap)]={'H':H,'C':C,'index':i}
            for L in range(4,22):
                actual=max(a+gap,end-L)
                total=low-(end-4)+actual
                assert total==24*gap+max(gap,end-a-L)
                totals.append(dict(rule=rule,gap=gap,L=L,forced=end-a,other=24,death=actual,
                                   H=top,C=total,upper=F(top,36)-F(total,38)))
    write(ROOT/'results/tie_cost.csv',totals)
    (ROOT/'certificates/tie_cost.json').write_text(json.dumps(checks,separators=(',',':'))+'\n')
    print('PASS',len(totals),'sharp upper bounds with payment for the other 24 dates')

if __name__=='__main__':
    main()
