"""Two plot bounds for a difference in mean stage times.

Only the two panel streams U and T are used. For each arm a single joint
history is adverse for every score J-rT, 0 <= r <= 1. This file needs
only the standard library and the tabulated rank locations.
"""
import csv
import json
from itertools import accumulate
from fractions import Fraction as F
from math import floor,ceil
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
E=181
H=700

def read(group,source,axis,px):
    data={'U':[],'T':[]}
    with (ROOT/'inputs'/(source+'.csv')).open() as f:
        for z in csv.DictReader(f):
            kind=z['kind']
            if z['series']!=group or kind not in data:
                continue
            assert int(z['rank'])==len(data[kind])+1
            flag=z['reading']
            if flag=='covered':
                data[kind].append((E,H))
                continue
            day,scale,x=[F(z[k]) for k in ('day','days_per_px','px')]
            if kind=='T' and group.startswith('2'):
                if axis=='outer':
                    scale=F(200,280)
                    day=300+scale*(x-F('233.5'))
                if axis=='piece' and x>F('368.5'):
                    scale=F(100,145)
                    day=400+scale*(x-F('368.5'))
            extra=2 if flag in ('first','thin','edge') else 0
            radius=1+(px+extra)*scale
            data[kind].append((max(E,ceil(day-radius)),H if flag=='edge' else min(H,floor(day+radius))))
    assert len(data['U'])==len(data['T'])>0
    return data

def limits(group,scale,px):
    readings=[('reference','base'),('reference','outer'),('reference','piece'),('second','base')]
    if scale=='reference':
        readings=readings[:1]
    elif scale!='hull':
        raise ValueError('unknown scale')
    sets=[read(group,*z,px) for z in readings]
    return {k:[(min(x[0] for x in b),max(x[1] for x in b))
               for b in zip(*(s[k] for s in sets),strict=True)] for k in ('U','T')}

def tighten(bounds):
    a,b=zip(*bounds)
    lo=list(accumulate(a,max))
    hi=list(accumulate(reversed(b),min))[::-1]
    if any(i>j for i,j in zip(lo,hi,strict=True)):
        raise ValueError('inconsistent ranks')
    return lo,hi

def corners(bands,du,dt,e=E):
    # Each row has recorded (exit,death) then true (exit,death).
    if du<0 or dt<0:
        raise ValueError('negative lag')
    a,b=tighten(bands['U'])
    c,d=tighten(bands['T'])
    result={'low':[],'high':[],'earliest_death':[]}
    for l,u,m,v in zip(a,b,c,d,strict=True):
        if l>v:
            raise ValueError('exit cannot precede death')
        j=max(e,l-du)
        top=min(u,v)
        t=max(m,top)
        result['low'].append((l,v,j,v))
        result['high'].append((top,t,top,max(top,m-dt)))
        result['earliest_death'].append((l,max(l,m),j,max(j,max(l,m)-dt)))
    return result

def summaries(HH,CC,k,e=E,h=H):
    if k<0:
        raise ValueError('negative loss count')
    n=len(HH['low'])+k
    m=len(CC['high'])+k
    def contrast(first,second,col,addH,addC):
        return F(sum(z[col] for z in first)+k*addH,n)-F(sum(z[col] for z in second)+k*addC,m)
    # A high-death C witness is obtained by using its low-score corner.
    minimum=contrast(HH['earliest_death'],CC['low'],3,e,h)
    a=contrast(HH['low'],CC['high'],2,e,h)
    b=contrast(HH['low'],CC['high'],3,h,h)
    ans=dict(min_total=minimum,corner_pre=a,corner_total=b,half_margin=2*a-b)
    if minimum>0:
        assert b>=minimum
        ans['clipped_share']=max(F(0),min(F(1),a/b))
        ans['share']=a/b if 0<=a<=b else ''
    else:
        ans['clipped_share']=ans['share']=''
    return ans

def main():
    evidence={}
    rows=[]
    for px in (3,5,10):
        for scale in ('reference','hull'):
            for lag in (0,4):
                for group in '12':
                    x,y=(corners(limits(group+a,scale,px),lag,lag) for a in 'HC')
                    evidence[f'{px}/{scale}/{lag}/{group}']={'H':x,'C':y}
                    for k in (0,1,2):
                        rows.append(dict(px=px,scale=scale,lag=lag,series=group,k=k,**summaries(x,y,k)))
    with (ROOT/'results/two.csv').open('w',newline='') as f:
        a=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        a.writeheader()
        a.writerows(rows)
    (ROOT/'certificates/two.json').write_text(json.dumps(evidence,separators=(',',':'))+'\n')
    print('PASS',len(rows),'two-panel scenarios')
if __name__=='__main__':
    main()
