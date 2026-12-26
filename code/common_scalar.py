"""Is a single baseline contrast available on every recorded table?"""
from fractions import Fraction as F
from stages import ROOT,MED,write,intervals
from calendar_check import prior
from expanded import hull
from ledgers import options

def endpoint(g,box):
    # Propagate extrema of sums of a, b, c, d for each terminal pair.
    paths={(0,0):(1,(0,)*8)}
    for j in range(16):
        state={}
        for b,d in options(g,box,j):
            vals=(prior(b),b,prior(d),d)
            inc=vals+tuple(-y for y in vals)
            preds=[v for (m,t),v in paths.items() if m<=b and t<=d and
                   (j!=8 or (b+m==2*MED[g][1] and d+t==2*MED[g][0]))]
            if preds:
                z=tuple(max(u[i] for n,u in preds)+x for i,x in enumerate(inc))
                state[b,d]=sum(n for n,u in preds),z
        paths=state
    assert paths
    scores=[max(u[i] for n,u in paths.values()) for i in range(8)]
    return sum(n for n,u in paths.values()),scores[:4],[-x for x in scores[4:]]

def run():
    rows=[]
    for name,make in [('reference',intervals),('widened',hull)]:
        (h,maxH,minH),(c,maxC,minC)=[endpoint(g,make(g,3)) for g in ('2H','2C')]
        a,b=[F(maxH[i]-minC[i+1],16) for i in (0,2)]
        u,v=[F(minH[i+1]-maxC[i],16) for i in (0,2)]
        lower=max(a,b)
        upper=min(u,v)
        rows.append(dict(model=name,tables=h*c,lo_M=a,lo_D=b,hi_M=u,hi_D=v,lo=lower,hi=upper,
                         strict_radius_limit=(upper-lower)/2 if upper>lower else 'empty'))
    write(ROOT/'results/common_scalar.csv',rows)
    print('PASS uniform scalar intervals',rows)
if __name__=='__main__':
    run()
