"""Independent enumeration of daily states, with no graph or rank-reader imports.

Each state is (matured, died mature, early exits, early deaths). Work backwards
to certify the existence of a full suffix and forwards for sharp prefix scores.
A negative control permits early exit to precede early death. No nominal
identity is needed. Calendar and lag scenarios are outside this verifier.
"""
import csv
from fractions import Fraction as F
from itertools import product
from functools import lru_cache
from math import ceil, floor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SAMPLE = {'1C':(38,29,582,582), '1H':(36,16,885,942),
          '2C':(16,16,564,558), '2H':(16,16,830,824)}
AGES = range(181,701)
ZERO = (0,0,0,0)

def rows(p):
    with (ROOT/p).open() as f:
        return list(csv.DictReader(f))

def windows(group,source,px,mode):
    n,m,_,_ = SAMPLE[group]
    sets = {key:[(181,700)]*size for key,size in [('T',n),('U',n),('M',m)]}
    for r in rows('inputs/'+source+'.csv'):
        if group!=r['series'] or r['reading']=='covered':
            continue
        k = r['kind']
        if k in 'MR' and (mode=='joint_count' or mode=='stack' and k=='M'):
            continue
        a = sets['M' if k=='R' else k]
        i = int(r['rank'])-1
        v = F(r['day'])
        w = 1+F(r['days_per_px'])*(px+2*int(r['reading'] in ('first','thin','edge')))
        a[i] = max(a[i][0],ceil(v-w)), min(a[i][1],700 if r['reading']=='edge' else floor(v+w))
    return sets

@lru_cache(maxsize=512)
def constraints(box):
    # Enforce each rank separately, including when neighboring windows overlap.
    low = [0]*701
    high = [len(box)]*701
    for i,(a,b) in enumerate(box):
        low[b] = max(low[b],i+1)
        high[a-1] = min(high[a-1],i)
    for i in range(181,701):
        low[i] = max(low[i-1],low[i])
    for i in reversed(range(181,700)):
        high[i] = min(high[i],high[i+1])
    return [range(l,h+1) for l,h in zip(low,high)]

def split(box,twice):
    i=(len(box)-1)//2
    j=len(box)//2
    if twice is None:
        yield constraints(tuple(box))
        return
    for a in range(box[i][0],box[i][1]+1):
        b=twice-a
        if b<a or not box[j][0]<=b<=box[j][1] or i==j and a!=b:
            continue
        altered=box.copy()
        altered[i],altered[j]=(a,a),(b,b)
        yield constraints(tuple(altered))

def candidates(t,T,U,M,m,equal,early):
    for u in U[t]:
        for g in range(max(u-early,M[t].start),min(u+1,m+1,M[t].stop)):
            x=u-g
            for v in T[t]:
                # A tied death of a maturer is allowed here. An optional
                # one-day gap will be imposed on the edge entering the state.
                for y in ((x,) if equal else range(max(0,v-g),min(v,x)+1)):
                    if 0<=v-y<=g:
                        yield (g,v-y,x,y)

def graph(n,m,T,U,M,equal,gap):
    # Postpone the deletion of unreachable prefixes to the forward sweep.
    tail={(m,m,n-m,n-m): ()}
    network=[]
    for t in reversed(AGES):
        valid={}
        for node in candidates(t,T,U,M,m,equal,n-m):
            g,b,x,y=node
            followers=[s for s in tail if s[0]>=g and b<=s[1] and x<=s[2] and y<=s[3]
                       and (not gap or s[1]<=g)]
            if followers:
                valid[node]=followers
        if not valid:
            return None
        network.append(valid)
        tail=valid
    if gap:
        tail={s:v for s,v in tail.items() if s[1]==0}
        network[-1]=tail
    return network if tail else None

def sweep(network,n,prices,targets):
    values={s:[181*n*(a+b) for a,b in prices] for s in network[-1]}
    for day,edges in zip(AGES,reversed(network),strict=True):
        if day in targets:
            yield day,[max(q) for q in zip(*values.values())]
        if day>=max(targets):
            break
        later={}
        for s,score in values.items():
            g,b,x,y=s
            after=[z+(n-g-x)*p+(n-b-y)*q for z,(p,q) in zip(score,prices,strict=True)]
            for nxt in edges[s]:
                if nxt in later:
                    later[nxt]=[max(i,j) for i,j in zip(after,later[nxt],strict=True)]
                else:
                    later[nxt]=after
        assert later
        values=later

def extrema(group,prices,targets,*,med=False,gap=False,equal=True,mode='linked',px=3,source='reference'):
    n,m,d,z=SAMPLE[group]
    base=windows(group,source,px,mode)
    U=constraints(tuple(base['U']))
    count=0
    opt={}
    for T,M in product(split(base['T'],d if med else None),split(base['M'],z if med else None)):
        net=graph(n,m,T,U,M,equal,gap)
        if not net:
            continue
        count+=1
        for day,vals in sweep(net,n,prices,targets):
            for k,v in zip(prices,vals,strict=True):
                tag=(day,k)
                opt[tag]=max(v,opt.get(tag,v))
    assert count>0
    return count,opt

def contrasts(batch,prices,targets,**scenario):
    h,x=extrema(batch+'H',prices,targets,**scenario)
    c,y=extrema(batch+'C',[(-a,-b) for a,b in prices],targets,**scenario)
    return (h,c),{(t,(a,b)):F(x[t,(a,b)],SAMPLE[batch+'H'][0])+
                         F(y[t,(-a,-b)],SAMPLE[batch+'C'][0]) for t in targets for a,b in prices}

PRICES={'total':(0,1),'juvenile':(1,0),'post':(-1,1)}
def components():
    return {k+'_'+label:(a*s,b*s) for k,(a,b) in PRICES.items()
                  for s,label in [(-1,'min'),(1,'max')]}
def compare(r,scores):
    for name,p in components().items():
        v=scores[int(r['h']),p]
        assert F(r[name])==(v if name.endswith('max') else -v),(r,name,v)

def controls():
    for batch in '12':
        _,scores=contrasts(batch,list(components().values()),AGES)
        ref=[r for r in rows('results/horizons.csv') if r['series']==batch]
        assert [int(r['h']) for r in ref]==list(AGES)
        for r in ref:
            compare(r,scores)
        print('PASS daily endpoints',batch,len(scores),flush=True)
    target=[r for r in rows('results/restricted.csv') if r['axis']=='base' and
            r['file']=='reference' and r['px']=='3']
    assert len(target)==4
    target+=rows('results/with_medians.csv')
    for r in target:
        prices=list(components().values())
        low,high=F(r['ratio_min']),F(r['ratio_max'])
        margins=[(-low.denominator,low.numerator),(high.denominator,-high.numerator)]
        day=int(r['h'])
        count,scores=contrasts(r['series'],prices+margins,[day],med=True,gap=r.get('minimum_gap')=='1')
        if 'boxes_H' in r:
            assert count==(int(r['boxes_H']),int(r['boxes_C']))
        compare(r,scores)
        assert scores[day,(0,-1)]<0 and all(scores[day,m]==0 for m in margins)
        print('PASS medians',r['series'],day,count,low,high,flush=True)
    p=(-1,1)
    for r in rows('results/lock.csv'):
        if r['h']!='365':
            continue
        _,scores=contrasts('1',[p],[365],med=r['medians']=='1',gap=r['gap']=='1',
                  equal=r['shared']=='1',px=int(r['px']),source=r['reader'])
        assert scores[365,p]==F(r['residual_hi'])
    print('PASS day 365, shared and deliberately separate early dates',flush=True)

def early_days():
    p=(-1,1)
    for model,stop in [('joint_count',218),('stack',453),('linked',453)]:
        _,scores=contrasts('1',[p],AGES,mode=model)
        assert [j for j in AGES if scores[j,p]<0]==list(range(213,stop+1))
        print('PASS',model,213,stop,scores[365,p],flush=True)
        yield from (dict(model=model,h=t,upper=scores[t,p]) for t in AGES)
if __name__=='__main__':
    controls()
    checks=list(early_days())
    assert [(r['model'],int(r['h']),F(r['upper'])) for r in rows('results/negative_days.csv')]==[
        (r['model'],r['h'],r['upper']) for r in checks]

