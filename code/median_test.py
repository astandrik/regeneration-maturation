"""Refine reassignment sensitivity with printed medians and strictly ordered stages.

This file computes exact rational tails over finite unions of rank-band boxes.
Multiplicities always count labeled subjects. Cases with unresolved first steps
and sparse ranks retain full multiplicity.
"""
from pathlib import Path
import sys,json
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb
from stages import ROOT,N,MED,END,ENTRY,variants,write,read
from shuffle import envelope,Swap

@lru_cache(maxsize=200)
def spectrum(xs):
    # Independent encoding of subset counts, using exact arbitrary-precision digits.
    assert all(0<=v<=END-ENTRY for v in xs)
    size=10
    if len(xs)>78:raise ValueError('too many observed labels')
    l=len(xs)
    shift=min(xs)
    poly=[1]+[0]*l
    for i,x in enumerate(xs):
        for k in range(i+1,0,-1):
            poly[k]+=poly[k-1]<<((x-shift)*size*8)
    table=[]
    for k,x in enumerate(poly):
        digits=(x.bit_length()+8*size-1)//(8*size)
        b=x.to_bytes(size*digits,'little')
        row={k*shift+i:int.from_bytes(b[size*i:size*(i+1)],'little')for i in range(digits)}
        assert sum(row.values())==comb(l,k)
        table.append({v:c for v,c in row.items()if c})
    return table

class PackedSwap(Swap):
    def __init__(self,h,c):
        self.h=h;self.c=c;self.cache={}
        self.left=spectrum(tuple(h));self.right=[]
        for m in spectrum(tuple(c)):
            z=list(m);cdf=[0]
            for x in z:cdf.append(cdf[-1]+m[x])
            self.right.append((z,cdf))

    def prob(self,u=None,v=None):
        """u, v are the post-entry times of one extra H, C subject, if present."""
        hs=[0] if u is None else [0,1]
        cs=[0] if v is None else [0,1]
        k=0
        for i,j in product(hs,cs):
            margin=j*(v or 0)-i*(u or 0)
            for a in range(len(self.h)+1):
                b=a+i-j
                if 0<=b<=len(self.c):k+=self.pairs(a,b,margin)
        total=comb(len(self.h)+len(self.c)+len(hs)+len(cs)-2,len(self.h)+len(hs)-1)
        return F(k,total)

def frontier(actors,metric,early):
    profiles={}
    stack=list(enumerate(actors))
    cuts=0
    while stack:
        i,obj=stack.pop()
        ages,achieved=envelope(obj,metric=='J',early)
        if achieved:
            profiles[tuple(ages)]=(i,obj)
            continue
        sg=-1 if early else 1
        obj.support(sg*int(metric=='J'),sg*int(metric=='T'),cert=(proof:={}))
        obs=sorted(row[3+(metric=='T')]-ENTRY for row in proof['history'])
        j=next(k for k in range(len(obs))if obs[k]!=ages[k])
        day=(obs[j]+ages[j])//2+ENTRY
        children=list(obj.refinements(metric,day,j+1))
        assert len(children)==2
        cuts+=1
        stack.extend((i,v) for v in children)
    if cuts:print('Frontier splits',actors[0].series,metric,actors[0].d,cuts,flush=True)
    sign=1 if early else -1
    return [(k,v)for k,v in profiles.items()if not any(l!=k and all((a-b)*sign<=0 for a,b in zip(l,k))for l in profiles)]

def curves(pair,metric,tag,cert):
    early=frontier(pair[0],metric,True)
    late=frontier(pair[1],metric,False)
    tests=[(PackedSwap(u,v),i,j) for i,(u,_) in enumerate(early)for j,(v,_)in enumerate(late)]
    def compute(x,y):
        return max((m.prob(x,y),i,j)for m,i,j in tests)
    for label,x,y in [('none',None,None),('extra_H',0,None),('extra_C',None,519),
                      ('both',0,519),('one_day',1,518)]:
        p,i,j=compute(x,y)
        for tr,k,side,actor in [(True,i,'H',early[i][1][1]),(False,j,'C',late[j][1][1])]:
            name=(tag['series']+'-'+tag['scenario']+'-'+metric+'-'+side+'-'+str(k))
            if name not in cert:
                sg=-1 if tr else 1
                obj=actor.support(sg*int(metric=='J'),sg*int(metric=='T'),cert=(rec:={}))
                w=rec['history']
                cert[name]=dict(hist=w,frontier_index=k,box=(early if tr else late)[k][1][0],extra=actor.extra,pre=obj[0],lived=obj[1])
        yield dict(**tag,metric=metric,case=label,front_H=len(early),front_C=len(late),
                   Hprofile=i,Cprofile=j,numer=p.numerator,denom=p.denominator,tail=float(p))
    # Tipping dates with one omitted subject per arm.
    if tag['series']=='2':
        for x in (0,1,19,49,99):
            a,b=-1,520
            while b-a>1:
                y=(b+a)//2
                if compute(x,y)[0]>=F(1,20):b=y
                else:a=y
            low=compute(x,a)[0] if a>=0 else ''
            high=compute(x,b)[0]if b<520 else ''
            assert (low==''or low<F(1,20))and (high==''or high>=F(1,20))
            TIPS.append(dict(**tag,metric=metric,H_day=x+ENTRY,C_first=b+ENTRY if high!=''else 'none',
                             prev_p=str(low),cross_p=str(high)))

TIPS=[]
def main():
    cert={};allrows=[]
    for e in '12':
        for scenario,med,gap,d in [('base',False,0,0),('med_strict',True,1,0),
                                    ('med_strict_delay',True,1,4)]:
            tag=dict(series=e,scenario=scenario)
            pair=[list(variants(e+s,medians=med,gap=gap,d=d,recorded_gap=gap))for s in 'HC']
            for group in pair:assert group
            for v in ['T','J']:
                rows=list(curves(pair,v,tag,cert))
                allrows.extend(rows)
                print(e,scenario,v,len(pair[0]),len(pair[1]),rows[0]['front_H'],rows[0]['front_C'],
                      [round(r['tail'],8)for r in rows],flush=True)
    assert len(allrows)==60
    write(ROOT/'results/medians.csv',allrows)
    write(ROOT/'results/tipping.csv',TIPS)
    (ROOT/'certificates/median.json').write_text(json.dumps(cert,separators=(',',':'))+'\n')
    print('PASS 60 sharp permutation maxima, listed compatible histories and extra-record tipping dates')
if __name__=='__main__':main()

