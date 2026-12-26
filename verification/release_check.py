"""Read the same three rank sets directly, check costs and exceptional dates.

This checker uses the daily verifier's independent state graph. It imports
neither the paper's flow code nor the routines that compute the tables.
"""
from fractions import Fraction as F
from statistics import median
from math import floor,ceil
from itertools import product
import json
from daily import ROOT,rows,SAMPLE,constraints,split,graph,AGES,sweep

def data(g,reader):
    n,m,_,_=SAMPLE[g]
    bounds={k:[] for k in 'TUMR'}
    if reader=='independent':
        for z in rows('inputs/alternate.csv'):
            if z['group']==g:
                bounds[z['kind']].append((int(z['low']),int(z['high'])))
    else:
        bank=[]
        for f in (['reference'] if reader=='reference' else ['reference','second']):
            bundle={k:[] for k in bounds}
            for z in rows('inputs/'+f+'.csv'):
                if z['series']!=g:
                    continue
                k=z['kind']
                flag=z['reading']
                if flag=='covered':
                    bundle[k].append((181,700))
                    continue
                d,w,x=map(F,(z['day'],z['days_per_px'],z['px']))
                coords=[(d,w)]
                if reader=='widened' and f=='reference' and g[0]=='2' and k=='T':
                    coords.append((300+F(200,280)*(x-F('233.5')),F(200,280)))
                    if x>F('368.5'):
                        coords.append((400+F(100,145)*(x-F('368.5')),F(100,145)))
                fac=5 if flag in ('first','edge','thin') else 3
                left=min(ceil(a-r*fac-1) for a,r in coords)
                right=700 if flag=='edge' else max(floor(a+r*fac+1) for a,r in coords)
                bundle[k].append((max(left,181),min(right,700)))
            bank.append(bundle)
        for k in bounds:
            for values in zip(*(s[k]for s in bank),strict=True):
                l,r=zip(*values)
                bounds[k].append((min(l),max(r)))
    assert tuple(map(len,bounds.values()))==(n,n,m,m)
    return bounds

def networks(g,reader,med,link):
    n,m,dt,mt=SAMPLE[g]
    b=data(g,reader)
    u=constraints(tuple(b['U']))
    mat=b['R']
    if med:
        mat=[(max(a,c),min(v,d)) for (a,v),(c,d) in zip(mat,b['M'],strict=True)]
    for t,x in product(split(b['T'],dt if med else None),split(mat,mt if med else None)):
        paths=graph(n,m,t,u,x,link,False)
        if paths:
            yield paths

def full_claims():
    total=0
    for z in rows('results/readings.csv'):
        for med in [False,True]:
            r=F(z['full'] if med else z['stack'])
            net=F(0)
            for side,sgn in [('H',-1),('C',1)]:
                g=z['family']+side
                n=SAMPLE[g][0]
                p=(sgn*r.denominator,-sgn*r.numerator)
                vals=[next(sweep(d,n,[p],{700}))[1][0]
                      for d in networks(g,z['reader'],med,True)]
                net+=F(max(vals),n)
            assert net==0
            total+=1
    print('PASS',total,'daily-state certificates for the state and linked shares')

def running(net,sign):
    # Use identical signed targets even in the intentionally split model.
    prev={s:(0,0) for s in net[-1]}
    for day,edges in zip(AGES,reversed(net),strict=True):
        if day>=365:
            break
        nxt={}
        for s,(x,y) in prev.items():
            m,b,e,d=s
            v=x+sign*(m-b)
            w=y+sign*(m-b+e-d)
            for child in edges[s]:
                a,c=nxt.get(child,(v,w))
                nxt[child]=(max(a,v),max(c,w))
        prev=nxt
    return tuple(map(max,zip(*prev.values())))

def compare_labels():
    table=rows('results/shared.csv')
    for reader,linked in product(['reference','independent'],[True,False]):
        ans={}
        for a,sgn in [('H',1),('C',-1)]:
            best=[running(net,sgn)for net in networks('1'+a,reader,True,linked)]
            ans[a]=tuple(sgn*max(v)for v in zip(*best))
        for ix,score in enumerate(['maturers','residual']):
            z,=[r for r in table if r['reader']==reader and
                r['linked']==str(int(linked)) and r['score']==score]
            assert ans['H'][ix]==int(z['H']) and ans['C'][ix]==int(z['C'])
            assert F(z['high'])==F(ans['H'][ix],36)-F(ans['C'][ix],38)
    print('PASS direct checks of the 8 paired, split and residual targets')

def anomaly():
    records=json.loads((ROOT/'certificates/anomaly.json').read_text())
    count=0
    for z in rows('results/anomaly.csv'):
        if z['px']!='3':
            continue
        d=int(z['delay'])
        lag=int(z['exception'])
        key='/'.join(z[k] for k in ('reader','px','delay'))
        group=records[key]
        for side in 'HC':
            g='1'+side
            bounds=data(g,z['reader'])
            n,m,dt,mt=SAMPLE[g]
            a=[list(x)for x in group[side]]
            if side=='C' and lag>d:
                ix=group['index']
                assert a[ix][1:]==[307,328,307,324]
                a[ix][4]=328-lag
            assert len(a)==n and sum(x[0] for x in a)==m
            for i,(s,j,t,u,v) in enumerate(a):
                cap=lag if side=='C' and i==group.get('index') else d
                assert 181<=u<=v<=700 and 181<=j<=t<=700 and u<=j<=u+d and v<=t<=v+cap
                assert s==1 or s==0 and j==t and u==v
            for k in 'TUMR':
                ages=sorted(x[2 if k=='T' else 1] for x in a if x[0] or k in 'TU')
                if k in 'TM':
                    assert 2*median(ages)==(mt if k=='M' else dt)
                assert all(l<=v<=h for v,(l,h) in zip(ages,bounds[k],strict=True))
            assert sum(min(v,365)-min(u,365) for _,_,_,u,v in a)==int(z[side])
        assert F(z['upper'])==F(int(z['H']),36)-F(int(z['C']),38)
        if d==4:
            assert (int(z['H']),int(z['C']))==(5,21-lag)
            assert (F(z['upper'])>0)==(lag>=16)
        count+=1
    assert count==38
    print('PASS both readings and all 38 primary age-365 exceptional-delay scenarios')
if __name__=='__main__':
    compare_labels()
    full_claims()
    anomaly()
