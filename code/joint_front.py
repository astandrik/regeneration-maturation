"""Combined stress surface and exact half-share breakpoints."""
from stages import ROOT,arm,write,N
from analysis import missing
from math import log,sqrt
from fractions import Fraction as F
import json

def main():
    rows=[];witnesses={}
    for e in '12':
        for px in (3,4,5,6,7,8,9,10):
            a,b=[arm(e+g,px=px,d=4)for g in 'HC']
            h=a.support(-2,1,cert=(hh:={}))
            c=b.support(2,-1,cert=(cc:={}))
            # An omitted H member contributes 181 - cap. An omitted
            # control contributes 700 to the unnormalized half-share score.
            gap=lambda cap:F(2*h[0]-h[1]+181-cap,a.n+1)-F(2*c[0]-c[1]+700,b.n+1)
            # The records can be omitted independently. At these extrema,
            # adding one to both groups is always least favorable.
            assert 2*h[0]-h[1]>=181*a.n and 2*c[0]-c[1]<=700*b.n
            trigger=next((l for l in range(520) if gap(l)<0),None)
            s=missing(a,b,1,519);z=missing(a,b,1,47)
            assert s['min_total']>0
            assert (s['share']<F(1,2))==(trigger is not None)
            assert z['share']>=F(1,2)
            rows.append(dict(series=e,px=px,delay=4,k=1,half_margin=gap(519),
                             share=s['share'],first_failing_cap=trigger if trigger is not None else 'none',
                             floor_at_47=z['share'],life_lower=s['min_total']))
            if e=='2'and px in (7,8,10):
                witnesses[px]=dict(H=hh['history'],C=cc['history'],Hpre=h[0],HT=h[1],
                                   Cpre=c[0],CT=c[1],threshold=trigger)
    write(ROOT/'results/joint_front.csv',rows)
    (ROOT/'certificates/half.json').write_text(json.dumps(witnesses,indent=1)+'\n')
    noise=[]
    for e in '12':
        a,b=[arm(e+g)for g in 'HC']
        radius=519*sqrt(log(20)*(1/a.n+1/b.n)/2)
        for outcome,j,t in [('T',0,1),('J',1,0),('J-T/2',2,-1)]:
            v=a.support(-j,-t);u=b.support(j,t)
            low=(F(j*v[0]+t*v[1],a.n)-F(j*u[0]+t*u[1],b.n))/(2 if j==2 else 1)
            noise.append(dict(series=e,score=outcome,min_mean=low,radius=radius,
                              lower=float(low)-radius))
    write(ROOT/'results/radii.csv',noise)
    print('PASS half-share stress and bounded-mean comparisons',len(rows),len(noise))

if __name__=='__main__':main()
