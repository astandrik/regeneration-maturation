"""Predeclared and diagnostic changes in the observation bands; no selection of a favorable panel."""
from pathlib import Path
from itertools import product
from fractions import Fraction as F
from stages import ROOT,MED,M,N,ENTRY,END,variants,arm,intervals,gain,write,read,Empty
from analysis import summarize,missing,PRICES

def calibrate():
    rows=[];first=[]
    for e in '12':
        configs=[('reference','base'),('second','base')]
        if e=='2':configs += [('reference','piecewise'),('reference','outer')]
        for reader,axis in configs:
            for px in [1,2,3,5,6,10]:
                a,b=[list(variants(e+g,px=px,file=reader+'.csv',axis=axis)) for g in 'HC']
                if not a or not b:
                    rows.append(dict(series=e,reader=reader,axis=axis,px=px,status='incompatible'))
                    continue
                vals=summarize(a[0],b[0],{},700)
                rows.append(dict(series=e,reader=reader,axis=axis,px=px,status='ok',**vals))
        for d in (0,4):
            for k in (0,1,2):
                # Find the first whole pixel allowance among 3..35 at which
                # the half-share is no longer guaranteed. Nestedness is checked.
                def margin(px):
                    a,b=[arm(e+g,px=px,d=d)for g in 'HC']
                    h,c=gain(a,b,-2,1)
                    H=a.support(-2,1);C=b.support(2,-1)
                    assert 2*h-c==F(2*H[0]-H[1],a.n)-F(2*C[0]-C[1],b.n)
                    gap=F(2*H[0]-H[1]-k*338,a.n+k)-F(2*C[0]-C[1]+k*700,b.n+k)
                    tmin=F(a.support(0,-1)[1]+k*181,a.n+k)-F(b.support(0,1)[1]+k*700,b.n+k)
                    return min(tmin,gap),gap,tmin
                lo,hi=2,36
                while hi>lo+1:
                    p=(lo+hi)//2
                    z,f,t=margin(p)
                    if f>=0 and t>0:lo=p
                    else:hi=p
                left=margin(lo)if lo>=3 else None
                right=margin(hi)if hi<=35 else None
                assert left is None or (left[1]>=0 and left[2]>0)
                assert right is None or (right[1]<0 or right[2]<=0)
                first.append(dict(series=e,d=d,k=k,first_failed=hi if hi<36 else '>35',
                                  last_good_margin=left[1] if left else '',first_bad_margin=right[1] if right else '',
                                  first_bad_life=right[2] if right else ''))
    keys=list(max(rows,key=len))
    write(ROOT/'results/optical.csv',[{k:r.get(k,'') for k in keys} for r in rows])
    write(ROOT/'results/error_radius.csv',first)

def cross():
    rows=[]
    for e in '12':
        designs=[('reference','base','linked'),('reference','base','stack'),
                 ('reference','base','loose'),('second','base','linked')]
        if e=='2':designs += [('reference',x,'linked')for x in ('piecewise','outer')]
        for (reader,axis,model),px,d in product(designs,[3,5,10],[0,4]):
            a,b=[arm(e+g,px,model=model,file=reader+'.csv',axis=axis,d=d)for g in 'HC']
            for k in [0,1,2]:
                z=missing(a,b,k,519)
                rows.append(dict(series=e,reader=reader,axis=axis,model=model,px=px,d=d,k=k,
                                 life=z['min_total'],floor=z['share'],
                                 percent=float(100*z['share'])if z['share']!=''else ''))
    write(ROOT/'results/cross.csv',rows)
    print('PASS',len(rows),'joint sensitivity settings')

def medians():
    res=[]
    for e in '12':
        cases=[('reference','base',3),('second','base',3),('reference','base',1)]
        if e=='2':
            cases += [('reference','piecewise',3),('reference','outer',3)]
        for (reader,axis,px),gap in product(cases,[0,1]):
            a,b=[list(variants(e+g,px,file=reader+'.csv',axis=axis,medians=True,gap=gap)) for g in 'HC']
            row=dict(series=e,file=reader,axis=axis,px=px,minimum_gap=gap,boxes_H=len(a),boxes_C=len(b))
            if a and b:row.update(summarize(a,b,{},700))
            res.append(row)
    write(ROOT/'results/restricted.csv',res)

def reference_medians(ref):
    # Verify both endpoints in every case also reported with medians imposed.
    # Cache per-arm supports one box at a time to limit peak memory.
    from stages import best
    checks=0
    for px,g in product([1,3,5,10],N):
        targets=[r for r in read(ref/'results/groups.csv')
                 if r['series']==g and r['px']==str(px) and r['median']=='1']
        assert len(targets)==9
        strongest={}
        for a in variants(g,px,medians=True):
            for r in targets:
                j,t=PRICES[r['what']]
                for sg,field in [(1,'sum_max'),(-1,'sum_min')]:
                    h=int(r['horizon']);u,v=best(a,j*sg,t*sg,h)
                    name=h,r['what'],field
                    val=sg*(j*u+t*v)
                    strongest[name]=max(strongest.get(name,val),val)
        for r in targets:
            for sg,field in [(1,'sum_max'),(-1,'sum_min')]:
                name=int(r['horizon']),r['what'],field
                assert sg*strongest[name]==int(r[field]),(px,g,name)
                checks+=1
    print('PASS',checks,'median-constrained endpoints')

if __name__=='__main__':
    import sys
    if len(sys.argv)==2:reference_medians(Path(sys.argv[1]))
    else:
        calibrate()
        cross()
        medians()

