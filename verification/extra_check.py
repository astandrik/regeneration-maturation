"""Check imposed extra markers and two-clock alternatives via calendar enumeration."""
from fractions import Fraction as F
from itertools import product
from statistics import median
from visit_enum import load,START,MED,menus,lists,strict_match

def fits(extra,series,rad,cal):
    boxes=menus(series)
    for row in extra:
        if row['g']!=series:
            continue
        k='M' if row['kind']=='M' else 'D'
        v=boxes[k][int(row['rank'])-1]
        for a,b,y in [('t200','t600','y'),('c200','c600','y2')]:
            if (cal=='visual' and a!='t200') or (cal=='center' and a!='c200'):
                continue
            bottom,top,at=map(F,(row[a],row[b],row[y]))
            # Convert integer ages directly back to positions and test in pixels.
            keep={d for d in v if abs((600-d)*(bottom-top)/400+top-at)<=rad+(bottom-top)/400}
            v.intersection_update(keep)
    if cal=='both':
        for z in load('inputs/alternate.csv'):
            if z['group']==series:
                stream='D' if z['kind']=='T' else 'M'
                boxes[stream][int(z['rank'])-1].intersection_update(range(int(z['low']),int(z['high'])+1))
    mid=MED[series]
    return [(x,y) for x,y in product(lists(boxes['M'],mid[0]),lists(boxes['D'],mid[1]))
            if strict_match(x,y)]

def works(m,d,p,q):
    # Search for the two different fixed dates on an interior quarter-day grid.
    # The comparisons here are made for prescribed half-day targets only.
    for b,y in zip(m,d,strict=True):
        a,c=START[b],START[y]
        if not any(a<F(z,4)-q<=F(z,4)-p<=b for z in range(4*c+1,4*y+1)):
            return False
        if not any(c<F(z,4)+p<=F(z,4)+q<=y for z in range(4*a+1,4*b+1)):
            return False
    return True

def main():
    ex=load('inputs/extra.csv')
    assert len(ex)==8
    given=load('certificates/extra_visits.csv')
    assert len(given)==32
    bounds=load('results/extra_visits.csv')
    assert len(bounds)==2
    for item in bounds:
        g=item['arm']
        joint=fits(ex,g,F(1,2),'both')
        keep={(m,d)for m,d in joint if works(m,d,F(9,2),F(13,2))}
        assert len(joint)==int(item['options'])
        assert len(keep)==int(item['new_duration_range'])
        assert sum(works(m,d,4,6)for m,d in joint)==int(item['old_duration_range'])
        w=[r for r in given if r['arm']==g]
        assert [int(z['rank'])for z in w]==list(range(1,17))
        m,d=[tuple(int(z[k])for z in w)for k in ('b','d')]
        assert (m,d) in keep and sum(d)-sum(m)==62
        assert (median(m),median(d))==MED[g]
        for r in w:
            a,b,c,t,D,M=[F(r[k]) for k in ('a','b','c','d','hold_D','hold_M')]
            assert a==START[b] and c==START[t]
            for suffix,gap in [('short',F(9,2)),('long',F(13,2))]:
                s,u=F(r['M_'+suffix]),F(r['D_'+suffix])
                assert a<s<b<=c<D<t and a<M<b<=c<u<t
                assert D-s==u-M==gap
        print('PASS',g,'narrowest joint sample',len(joint),'duration switch',len(keep))
    for r in load('results/vertical.csv'):
        if r['mode']!='ref':
            continue
        counts=[len(fits(ex,g,F(r['px']),r['reader'])) for g in ('2C','2H')]
        assert counts[0]*counts[1]==int(r['pairs'])
    print('PASS extra visit constraints at all five allowances for both readings')
if __name__=='__main__':
    main()
