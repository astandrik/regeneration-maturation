"""HE-02 at day 365, medians imposed on reported ages, ties allowed.

Omitted rows and hidden phases are separate perturbations. For each bound
on recording delay we also allow either of these two additional changes.
"""
from fractions import Fraction as F
from stages import ROOT,write,variants
import json

def extreme(g,d):
    direction=1 if g=='1H' else -1
    candidates=[]
    for group in variants(g,d=d,medians=True):
        j,t=group.support(-direction,direction,365,cert=(w:={}))
        candidates.append((direction*(t-j),w['history']))
    value,hist=max(candidates)
    return value*direction,hist

def main():
    rows=[]
    examples={}
    for lag in range(5):
        h,a=extreme('1H',lag)
        c,b=extreme('1C',lag)
        base=F(h,36)-F(c,38)
        assert base<0
        # Any missed phase of at most four days can add at most four mature days.
        # The H optimizer supplies enough slots to attain the first sign reversal.
        enough=[i for i,z in enumerate(a) if not z[0] and 186<=z[4]<=365]
        def hidden(k):
            return F(h+4*k,36)-F(c,38)
        k=next(i for i in range(1,len(enough)+1) if hidden(i)>0)
        def omitted(m):
            return F(h+m,37)-F(c,38)
        m=next(i for i in range(1,184) if omitted(i)>0)
        assert hidden(k-1)<0 and omitted(m-1)<0 and 182+m<=365
        examples[str(lag)]={'H':a,'C':b,'four_day_slots':enough[:k]}
        rows.append(dict(max_lag=lag,H=h,C=c,upper=base,first_count=k,one_fewer=hidden(k-1),
                         at_count=hidden(k),first_days=m,one_day_less=omitted(m-1),at_days=omitted(m)))
    write(ROOT/'results/sign_stress.csv',rows)
    (ROOT/'certificates/sign_stress.json').write_text(json.dumps(examples,separators=(',',':'))+'\n')
    print('PASS',len(rows),'day-365 extrema and sign switches')

if __name__=='__main__':
    main()
