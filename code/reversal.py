"""Equal reported time and opposite actual durations, even with one exact clock.
Each displayed row is a member of a mathematical witness, not a measured animal.
"""
from fractions import Fraction as F
from statistics import median
from itertools import product
from calendar_check import prior,visit,fits,windows
from stages import ROOT,MED,intervals,read,write

SCHEMES=(('reference.csv','base'),('reference.csv','outer'),
         ('reference.csv','piecewise'),('second.csv','base'))

def common_bands(g,eps):
    bank=[intervals(g,eps,file=file,axis=ax)for file,ax in SCHEMES]
    return {k:[(max(lo for lo,hi in cell),min(hi for lo,hi in cell))
               for cell in zip(*(b[k]for b in bank))]for k in 'TUMR'}

def check(g,v,boxes):
    assert len(v)==16 and all(visit(g,m)and visit(g,d)and m<d for m,d in v)
    for b in boxes:
        for k,w in b.items():
            y=sorted(p[1 if k=='T' else 0]for p in v)
            assert all(x<=a<=z for a,(x,z)in zip(y,w,strict=True))
            assert median(y)==MED[g][0 if k=='T'else 1]

def make():
    rows=[];contrasts=[]
    for scenario in ['base3','all6']:
        for g in ['2C','2H']:
            if scenario=='base3':
                v=[(int(u['recorded_M']),int(u['recorded_D'])) for u in read(ROOT/'certificates/visits.csv') if u['group']==g]
                check(g,v,[intervals(g)])
            else:
                v=fits(g,common_bands(g,6),F(1,2))
                check(g,v,[intervals(g,6,file=f,axis=a)for f,a in SCHEMES])
                assert not fits(g,common_bands(g,5),None)
            assert min(m-prior(m)for m,d in v)==min(d-prior(d)for m,d in v)==3
            for i,(m,d)in enumerate(v,1):
                death=min(d,m+4)
                transition=min(m,d-6)
                assert max(prior(d),prior(m)+6)<death
                assert max(prior(m),prior(d)-4)<transition
                row=dict(scenario=scenario,arm=g,rank=i,obs_M=m,obs_T=d,prev_M=prior(m),prev_T=prior(d),
                         same_T=death,same_M=transition)
                for delay in [4,5,6]:
                    for tm,td in [(death-delay,death),(transition,transition+delay)]:
                        assert prior(m)<tm<=m< td<=d and prior(d)<td and td-tm==delay
                    row['M_if_'+str(delay)]=death-delay
                    row['T_if_'+str(delay)]=transition+delay
                # Subtract a common half day to put every event strictly between
                # visits. This keeps all durations, group differences and the
                # appropriate exact event clock unchanged across worlds.
                for dt in (4,5,6):
                    for tm,td in ((death-dt,death),(transition,transition+dt)):
                        assert 2*prior(m)<2*tm-1<2*m<2*td-1<2*d and 2*prior(d)<2*td-1
                rows.append(row)
        for fixed in ['T','M']:
            for h,c in [(4,6),(5,5),(6,4)]:
                groups=[]
                for g,dt in [('2H',h),('2C',c)]:
                    rs=[r for r in rows if r['scenario']==scenario and r['arm']==g]
                    mk='same_M' if fixed=='M' else 'M_if_'+str(dt)
                    tk='same_T' if fixed=='T' else 'T_if_'+str(dt)
                    means=[F(sum(row[k]for row in rs),16)for k in ('obs_M','obs_T',mk,tk)]
                    groups.append(means)
                m,t,j,z=(a-b for a,b in zip(*groups))
                assert z-j==h-c and z>0
                if scenario=='base3':assert m==t==F(389,4)
                contrasts.append(dict(scenario=scenario,fixed=fixed,H=h,C=c,
                                      recorded_gain_T=t,recorded_gain_J=m,
                                      actual_gain_T=z,actual_gain_J=j,actual_gain_A=z-j))
    write(ROOT/'certificates/reversal.csv',rows)
    write(ROOT/'results/reversal.csv',contrasts)
    for grp in ['2C','2H']:
        data=[z for z in rows if z['scenario']=='base3'and z['arm']==grp]
        print(grp,[(k,sum(z[k]for z in data))for k in ['obs_M','obs_T','same_T','same_M']])
    print('PASS all clocks, both readings, common per-person contrasts -2, 0, +2')
if __name__=='__main__':make()

