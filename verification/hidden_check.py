"""Independent check by day increments. No cut network, no rank solver import.
An early death costs its age, unless assigned one of the hidden labels.
This code charges the bonus at the death itself, without integrating a tail.
"""
from pathlib import Path
from decimal import Decimal as Q
from fractions import Fraction as F
from itertools import product,combinations,combinations_with_replacement
from math import ceil,floor
import csv,json

ROOT=Path(__file__).resolve().parents[1]
def read(name):
    with (ROOT/name).open()as f:return list(csv.DictReader(f))

def make(g):
    n,m=(36,16) if g=='1H'else (38,29)
    bands={k:[] for k in 'TUMR'}
    for s in read('inputs/reference.csv'):
        if s['series']!=g:continue
        v=Q(s['day']);u=1+(3+2*(s['reading']in ['first','edge','thin']))*Q(s['days_per_px'])
        bands[s['kind']].append((max(181,ceil(v-u)),700 if s['reading']=='edge'else min(700,floor(v+u))))
    assert [len(bands[k])for k in 'TUMR']==[n,n,m,m]
    layers=[]
    states=[(0,0,0)]
    for t in range(181,701):
        def ok(j,k):
            return all((r<=t if i<j else h>t)for i,(r,h)in enumerate(bands[k]))
        choices={k:[j for j in range(len(bands[k])+1)if ok(j,k)]for k in 'TUMR'}
        links=[];new=[]
        for r,a,b in product(choices['U'],choices['T'],set(choices['M'])&set(choices['R'])):
            y=r-b
            if not (0<=y<=n-m and 0<=a-y<=b):continue
            st=(b,y,a-y)
            edges=[]
            for i,v in enumerate(states):
                if all(r<=z for r,z in zip(v,st)):
                    # Contact increments: delta_J = (dmature+died_early)*t,
                    # delta_T = (died_early+died_after)*t.
                    edges.append((i,v[1],(2*(st[0]-v[0])+y-v[1]-(st[2]-v[2]))*t))
            if not edges:continue
            new.append(st);links.append((y,edges))
        assert new
        layers.append((t,links))
        states=new
    assert states==[(m,n-m,m)]
    return layers,bands

def price(layers,k,L,maximize=False):
    opt=[0]
    for age,blocks in layers:
        v=2*min(L,max(0,age-182))
        tmp=[]
        for y,edges in blocks:
            values=[opt[idx]+change-v*max(0,y-max(n0,20-k)) for idx,n0,change in edges]
            tmp.append(max(values)if maximize else min(values))
        opt=tmp
    return opt[0]

def verify_hist(hist,bands,early):
    assert sum(r[0]==0 for r in hist)==early
    assert all(y==m and t==z and y<=t and (i==1 or t==m)
               for i,m,t,y,z in hist)
    for k,intervals in bands.items():
        vec=sorted(r[1+(k=='T')]for r in hist if k in 'TU'or r[0])
        assert all(l<=q<=r for (l,r),q in zip(intervals,vec,strict=True))
    return sum(2*x[1]-x[2] for x in hist)

def check():
    w=json.loads((ROOT/'certificates/hidden.json').read_bytes())
    C,c=make('1C');H,h=make('1H')
    upper=price(C,0,0,True)
    assert verify_hist(w['control'],c,9)==upper
    n=0
    for row in read('results/hidden.csv'):
        k=int(row['k'])
        caps=[(4,'margin4'),(518,'margin_unbounded')]
        if row['first_cap']!='none':
            L=int(row['first_cap']);caps.extend([(L-1,'left'),(L,'right')])
            assert F(row['right'])<0<=F(row['left'])
        else:assert F(row['margin_unbounded'])>=0
        for cap,what in caps:
            plan=w['cases'][f'{k}/{cap}']
            hist=plan['observed']
            amt=verify_hist(hist,h,20)
            # Independently select the k greatest rewards with an allocation DP.
            opt=[0]*(k+1)
            for z in hist:
                if z[0]:continue
                gain=min(cap,z[2]-182)
                for j in range(k,0,-1):
                    opt[j]=max(opt[j],opt[j-1]+gain)
            assert plan['lost_pre_days']==opt[k]
            val=price(H,k,cap)
            assert val==amt-2*opt[k]
            assert F(val,36)-F(upper,38)==F(row[what])
            n+=1
    return n

def test_hidden():
    tested=0
    for ages in combinations_with_replacement(range(182,187),4):
        for r,L in product(range(5),range(6)):
            exact=max(sum(min(L,t-182)for t in subset)for subset in combinations(ages,r))
            area=sum(min(r,sum(int(t>s)for t in ages))for s in range(182,182+L))
            assert exact==area
            tested+=1
    return tested
if __name__=='__main__':
    print('PASS early-stage classification, independent objective checks',check(),'small tests',test_hidden())

