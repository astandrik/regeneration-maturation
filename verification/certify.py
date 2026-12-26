"""Check integer primal histories and flow/cut witnesses without invoking maximization."""
from pathlib import Path
from fractions import Fraction as F
from collections import Counter
from statistics import median
from datetime import date
import csv,sys,json,copy,math
BASE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(BASE/'code'))
from stages import arm,N,M,MED,ENTRY,END,read
def check_history(g,r,have_median=False,strict=False,actual_delay=0):
    n=N[g]
    assert len(r)==n and sum(w[0]for w in r)==M[g]
    for status,m,t,y,z in r:
        assert status in (0,1) and 181<=m<=t<=700 and 181<=y<=z<=700
        assert y<=m<=y+actual_delay and z<=t<=z+actual_delay
        if not status:assert m==t and y==z
        if strict and status:assert m<t and y<z
    mlist=sorted(u[1]for u in r if u[0])
    tl=sorted(u[2]for u in r);ul=sorted(u[1]for u in r)
    if have_median:assert (median(tl),median(mlist))==MED[g]
    for row in read(BASE/'inputs/reference.csv'):
        if row['series']!=g or row['reading']=='covered':continue
        val={'T':tl,'M':mlist,'R':mlist,'U':ul}[row['kind']][int(row['rank'])-1]
        w=F(1)+(3 if row['reading']in ('middle','stack')else 5)*F(row['days_per_px'])
        d=F(row['day'])
        assert val>=d-w and (row['reading']=='edge' or val<=d+w)

def check_net(actor,z):
    p=actor.net
    assert z['h']==700 and z['clock']=='actual'
    raw=z['history'];check_history(actor.series,raw)
    assert all(r[1:3]==r[3:5]for r in raw)
    data={}
    for k,j,label,required in [('A',1,1,1),('B',2,1,1),('Z',1,-1,0)]:
        table=Counter(t[j]for t in raw if t[0]==required)
        for t in range(181,701):
            data[k,t]=data.get((k,t-1),0)+label*table[t]
    x=[data[k,t]for mode,k,t in p.labels]
    assert all(a<=val<=b for (a,b),val in zip(p.raw,x))
    assert all(x[v]-x[u]<=d for u,v,d in p.arcs)
    w=[(z['t']+z['j'] if k=='Z'else -z['t']if k=='B'else -z['j'])if t<700 else 0
       for mode,k,t in p.labels]
    source,sink=z['vertices']-2,z['vertices']-1
    side=set(z['selected'])|{source}
    assert len(side)==len(z['selected'])+1 and sink not in side
    assert all(0<=v<=source for v in side)
    arcs=[];offset=[];idx=0
    for low,hi,val,price in zip(p.L,p.U,x,w):
        offset.append(idx-low-1)
        for level in range(low+1,hi+1):
            assert (idx in side)==(level<=val)
            if price>0:arcs.append((source,idx,price))
            if price<0:arcs.append((idx,sink,-price))
            idx+=1
    assert idx==source
    pos=sum(k for u,v,k in arcs if u==source)
    assert pos==z['positive']
    logical=set()
    for i in range(len(p.L)):
        for y in range(p.L[i]+2,p.U[i]+1):
            v=offset[i]+y
            logical.add((v,v-1))
    for i,j,c in p.arcs:
        for y in range(p.L[j]+1,p.U[j]+1):
            if y-c>p.L[i]:
                assert y-c<=p.U[i]
                logical.add((offset[j]+y,offset[i]+y-c))
    arcs.extend((i,j,pos+1)for i,j in sorted(logical))
    assert len(arcs)==z['arcs']
    balance=[0]*(sink+1)
    assert len(set(i for i,f in z['flows']))==len(z['flows'])
    for k,f in z['flows']:
        assert 0<=k<len(arcs)
        a,b,capacity=arcs[k]
        assert type(f)is int and 0<f<=capacity
        balance[a]-=f;balance[b]+=f
    assert not any(balance[:source])
    assert -balance[source]==balance[sink]==z['flow_value']
    cut=sum(k for a,b,k in arcs if a in side and b not in side)
    assert cut==balance[sink]
    value0=N[actor.series]*700*(z['j']+z['t'])+sum(i*j for i,j in zip(p.L,w))
    pre=sum(h[1] for h in raw);lived=sum(h[2]for h in raw)
    assert z['pre']==pre and z['lived']==lived
    assert value0==z['base'] and value0+pos-cut==z['value']==z['j']*pre+z['t']*lived
    return F(pre,N[actor.series]),F(lived,N[actor.series])

def main():
    proofs=json.loads((BASE/'certificates/bounds.json').read_text())
    truth={r['series']:r for r in read(BASE/'results/bounds.csv') if
           r['px']=='3' and r['h']=='700'and r['model']=='linked'}
    n=0
    for group,bundle in proofs.items():
        actors={k:arm(group+k)for k in 'HC'}
        for tag,z in bundle.items():
            (u,v),(w,y)=[check_net(actors[k],z[k])for k in 'HC']
            purpose,ext=tag.split('_')
            j,t=u-w,v-y;assert t>0
            exact=F(truth[group][tag]);sign=1 if ext=='max'else -1
            assert {'total':t,'juvenile':j,'post':t-j,'ratio':j/t}[purpose]==exact
            obj=dict(total=(0,1),juvenile=(1,0),post=(-1,1),
                     ratio=(exact.denominator,-exact.numerator))[purpose]
            for k,s in [('H',sign),('C',-sign)]:
                assert (z[k]['j'],z[k]['t'])==(s*obj[0],s*obj[1])
            n+=2
        # Deliberately invalidate both the path and the dual. Reject each.
        for mode in ['path','flow','sign']:
            who='C' if mode=='flow' else 'H'
            z=copy.deepcopy(bundle['ratio_min'][who])
            if mode=='path':z['history'][0][2]=180
            if mode=='flow':z['flows'][0][1]+=1
            if mode=='sign':z['t']=-z['t']
            try:check_net(actors[who],z)
            except AssertionError:continue
            raise AssertionError('missed alteration '+mode)
    assert n==32
    print('PASS 32 paths, cut capacities, integral flow balances and prices. Rejected six mutations.')
    for tag,r in json.loads((BASE/'certificates/median.json').read_text()).items():
        e,key,obj,g,i=tag.split('-')
        check_history(e+g,r['hist'],key!='base',key!='base',4 if key.endswith('delay')else 0)
    print('PASS assignment witnesses, medians and clock shifts')
    rows=read(BASE/'certificates/equal.csv')
    for g in N:
        group=[[int(row[x])for x in ('mat','m','d','m','d')]for row in rows if row['g']==g]
        check_history(g,group,True,True)
        assert 2*sum(r[2]-r[1] for r in group)==5*N[g]
    print('PASS equal 2.5 recorded days in all 4 groups, strict and all medians')

if __name__=='__main__':main()

