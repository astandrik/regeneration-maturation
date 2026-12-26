"""Bounds for a homogeneous post-event duration on an irregular observation grid.

The calendar is a hypothetical interpretation of the published check days.
It is not an observation ledger. All latent dates here are constructions.
"""
from datetime import date,timedelta
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import statistics,json
from stages import N,MED,ROOT,ENTRY,END,DAYS,variants,intervals,write,read

DOB={'1':date(2023,8,18),'2':date(2025,1,29)}
def weekday(g,t):return (DOB[g[0]].weekday()+t)%7
def visit(g,t,offset=0):return (weekday(g,t)-offset)%7 in (1,4)
def prior(t):
    assert visit('2',t)
    return t-(4 if weekday('2',t)==1 else 3)
def windows(m,y):
    # With M in (p(m),m] and D in (p(y),y], common lag is in this open interval.
    return prior(y)-m,y-prior(m)

def fits(g,bands,lag):
    assert g[0]=='2' and N[g]==16
    prior_pairs={(ENTRY-1,ENTRY-1):[]}
    for k in range(16):
        lower=max(bands[c][k][0]for c in 'MRU')
        upper=min(bands[c][k][1]for c in 'MRU')
        lo,hi=bands['T'][k]
        fresh={}
        for m,y in product(range(lower,upper+1),range(lo,hi+1)):
            if not (visit(g,m) and visit(g,y) and m<y):continue
            if lag is not None:
                L,U=windows(m,y)
                if not L<lag<U:continue
            for (a,b),q in prior_pairs.items():
                if m<a or y<b:continue
                if k==8 and (m+a!=2*MED[g][1]or y+b!=2*MED[g][0]):continue
                fresh[m,y]=q+[(m,y)]
                break
        if not fresh:return []
        prior_pairs=fresh
    return next(iter(prior_pairs.values()))

def check_common(g,b):
    if not fits(g,b,None):return 'infeasible',[],[]
    # Finite upper bound using the second rank, valid under every matching.
    left=max(b[k][1][0] for k in 'MRU')
    right=b['T'][1][1]
    bound=right-left+4
    zs=[F(i,2) for i in range(1,2*bound+1)]
    cand=[x for x in zs if fits(g,b,x)]
    if not cand:return 'none',[],[]
    cert=[];ends=[]
    for x in cand:
        if cert and any(l<x<u for l,u in ends):continue
        v=fits(g,b,x)
        d=[windows(m,y)for m,y in v]
        ends.append((max(k[0]for k in d),min(k[1]for k in d)))
        cert.append(v)
    # Merge open intervals only when they overlap, not when endpoints touch.
    merged=[]
    for a,c in sorted(ends):
        if not merged or a>=merged[-1][1]:merged.append([a,c])
        else:merged[-1][1]=max(merged[-1][1],c)
    assert all(any(a<x<c for a,c in merged)==(x in cand)for x in zs)
    label=' U '.join('(%s,%s)'%(l,r)for l,r in merged)
    return label,cert,ends

def plot_calendar():
    rows=[];samples=[]
    for g in ['2C','2H']:
        for file,axis in [('reference.csv','base'),('reference.csv','outer'),
                          ('reference.csv','piecewise'),('second.csv','base')]:
            for px in [1,2,3,5,10]:
                b=intervals(g,px,'linked',file,axis)
                label,cs,ends=check_common(g,b)
                rows.append(dict(group=g,reading=file,axis=axis,px=px,common=label,
                                 paths=len(cs)))
                if file=='reference.csv'and axis=='base'and px==3:
                    v=fits(g,b,F(1 if g=='2C' else 7,2))
                    assert len(v)==16
                    assert [statistics.median(z)for z in zip(*v)]==list(reversed(MED[g]))
                    assert sum(y-m for m,y in v)==58
                    assert max(windows(m,y)[0]for m,y in v)==(3 if g=='2H'else 0)
                    assert min(windows(m,y)[1]for m,y in v)==7
                    print(g,label, 'verified fixed example')
                    for i,(m,y) in enumerate(v,1):
                        row=dict(group=g,rank=i,recorded_M=m,recorded_D=y,
                                 prior_M=prior(m),prior_D=prior(y))
                        for a in [F(7,2),F(4),F(6)]:
                            xs=max(F(prior(m)),prior(y)-a)
                            xe=min(F(m),y-a)
                            assert xs<xe
                            actual=xe
                            assert prior(m)<actual<=m<actual+a<=y and prior(y)<actual+a
                            token={F(7,2):'equal',F(4):'four',F(6):'six'}[a]
                            row[token+'_M']=str(actual);row[token+'_D']=str(actual+a)
                        samples.append(row)
    write(ROOT/'results/calendar.csv',rows)
    write(ROOT/'certificates/visits.csv',samples)

def penalty(a,offset):
    """Minimum number of recorded M and death dates away from weekday grid."""
    p=a.net;r=a.rec
    w=[0]*len(p.L)
    for i,t in enumerate(DAYS):
        off=int(not visit(a.series,t,offset))
        for k,s in [('A',1),('B',1),('Z',-1)]:
            w[r[k][i]]-=s*off
            if i:w[r[k][i-1]]+=s*off
    sol=p.maximize(w)
    hist=a.decode(sol.x)
    count=sum(int(not visit(a.series,y,offset))+mark*int(not visit(a.series,m,offset))
              for mark,m,y,_,_ in hist)
    assert -sol.value==count
    return count,hist

def min_off():
    rows=[];certs={}
    for g in N:
        for px in [3,5]:
            for gap in [0,1]:
                actors=list(variants(g,px,medians=True,gap=gap))
                assert actors
                for offset in (range(7)if px==3 and gap==1 else [0]):
                    val,hist=min(penalty(a,offset)for a in actors)
                    rows.append(dict(group=g,px=px,gap=gap,offset=offset,min_off=val,
                                     possible=int(val==0),boxes=len(actors)))
                    if px==3 and gap==1 and offset==0:certs[g]=hist
    write(ROOT/'results/offgrid.csv',rows)
    (ROOT/'certificates/offgrid.json').write_text(json.dumps(certs,indent=1)+'\n')

def calibrations():
    paths=read(ROOT/'certificates/visits.csv')
    rows=[]
    for g in ['2C','2H']:
        base=intervals(g)
        examples=[v for v in paths if v['group']==g]
        for file,ax in [('reference.csv','base'),('reference.csv','piecewise'),('reference.csv','outer'),('second.csv','base')]:
            for px in range(1,31):
                b=intervals(g,px,file=file,axis=ax)
                if all(l<=int(v['recorded_D'if k=='T'else'recorded_M'])<=r
                      for k in b for (l,r),v in zip(b[k],examples,strict=True)):break
            else:raise ValueError('unbounded comparison')
            rows.append(dict(group=g,file=file,axis=ax,first_integer_px_for_fixed_witness=px))
        for eps in range(3,16):
            bank=[base]+[intervals(g,eps,file=f,axis=a)for f,a in [('reference.csv','outer'),
                             ('reference.csv','piecewise'),('second.csv','base')]]
            merged={k:[(max(x for x,y in r),min(y for x,y in r))for r in zip(*[b[k]for b in bank])]
                    for k in 'TUMR'}
            if fits(g,merged,F(7,2)):break
        assert eps==max(row['first_integer_px_for_fixed_witness']for row in rows if row['group']==g)
    write(ROOT/'results/witness_axis.csv',rows)

if __name__=='__main__':
    plot_calendar()
    calibrations()
    min_off()
    print('PASS common-lag intervals and minimum number of off-grid records')

