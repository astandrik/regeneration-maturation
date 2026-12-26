"""Stress the early-death classification in HE-02, holding death dates fixed.

Hidden maturation is not in either maturation list. Events that were
observed by the study are read on the original integer clock. This
sensitivity model is separate from delayed registration and omitted animals.
"""
from fractions import Fraction as F
from stages import ROOT,ENTRY,END,N,M,arm,write
from graph import Potentials
import json

FIRST=ENTRY+1
LAST=END-FIRST

def saving(k,L,ages):
    return sum(min(L,max(0,v-FIRST))for v in sorted(ages,reverse=True)[:k])

def optimize(a,k,L,coeff=2):
    """Minimize coeff*J - T with at most k missed transitions among recorded early deaths.
    A copy of the negative cumulative early death count at day s is
    clipped by an auxiliary variable bounded above by the remaining count.
    """
    assert 0<=k<=a.n-a.m and 0<=L<=LAST and coeff>0
    assert not a.d and a.series=='1H'
    p=Potentials()
    for name,(l,r) in zip(a.net.labels,a.net.raw,strict=True):p.node(name,l,r)
    p.arcs.extend(a.net.arcs)
    bonus=[]
    for day in range(FIRST,FIRST+L):
        idx=p.node(('hidden','reward',day),0,k)
        # remaining early events = n-m+Z(day)
        p.arc(a.rec['Z'][day-ENTRY],idx,a.n-a.m)
        bonus.append(idx)
    p.tighten()
    w=[0]*len(p.raw)
    for s in range(0,END-ENTRY):
        w[a.rec['A'][s]]+=coeff
        w[a.rec['B'][s]]-=1
        w[a.rec['Z'][s]]+=1-coeff
    for idx in bonus:w[idx]=coeff
    op=p.maximize(w,(1-coeff)*a.n*END)
    plan=a.decode(op.x)
    eligible=[q[2]for q in plan if q[0]==0]
    assert min(eligible)>FIRST
    benefit=saving(k,L,eligible)
    assert benefit==sum(op.x[i]for i in bonus)
    raw=sum(v[3] for v in plan)
    total=sum(v[4] for v in plan)
    assert op.value==total-coeff*(raw-benefit)
    return -op.value,dict(observed=plan,lost_pre_days=benefit,reported_pre=raw,death_sum=total)

def main():
    c=arm('1C');h=arm('1H')
    # All compatible early deaths in H are early enough for either choice
    # of model but strictly after the minimum hypothetical maturity date.
    assert h.bands['T'][0][0]>FIRST
    u,v=c.support(2,-1,cert=(witness:={}))
    best_c=2*u-v
    cache={}
    def opt(k,L):
        if (k,L) not in cache:
            val,path=optimize(h,k,L)
            cache[k,L]=(F(val,h.n)-F(best_c,c.n),path)
        return cache[k,L]
    files={'control':witness['history'],'cases':{}}
    rows=[]
    for k in range(21):
        x,path=opt(k,LAST)
        y,_=opt(k,4)
        # First integer cap at which a strictly sub-half share is possible.
        lo,hi=-1,LAST+1
        if x>=0:lo=LAST
        else:
            while lo+1<hi:
                m=(lo+hi)//2
                if opt(k,m)[0]<0:hi=m
                else:lo=m
        assert lo>=0 and opt(k,lo)[0]>=0
        if hi<=LAST:assert opt(k,hi)[0]<0
        rows.append(dict(k=k,margin4=y,margin_unbounded=x,first_cap=hi if hi<=LAST else 'none',
                         left=opt(k,lo)[0],right=opt(k,hi)[0]if hi<=LAST else ''))
        for cap in {4,LAST,lo,hi}:
            if 0<=cap<=LAST:files['cases'][f'{k}/{cap}']=opt(k,cap)[1]
    write(ROOT/'results/hidden.csv',rows)
    (ROOT/'certificates/hidden.json').write_text(json.dumps(files,separators=(',',':'))+'\n')
    print('PASS',len(cache),'joint mortality / maturity price optimizations.')
    for row in rows:
        if row['k']in [0,6,7,8,9,10,15,20]:print(row)

if __name__=='__main__':main()

