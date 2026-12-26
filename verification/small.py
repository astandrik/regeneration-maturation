"""Independent small exhaustive checks, including deliberately impossible histories."""
from pathlib import Path
from itertools import combinations,product,combinations_with_replacement
from fractions import Fraction as F
from math import comb
import sys,random,json
BASE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(BASE/'code'))
from graph import Potentials,Empty
from stages import Arm,END
from shuffle import Swap,envelope
from calendar_check import windows
def graph_test():
    rng=random.Random(392671)
    ok=bad=queries=0
    for _ in range(380):
        d=rng.randrange(2,6)
        graph=Potentials()
        for i in range(d):
            lower=rng.randrange(-3,2)
            graph.node(str(i),lower,lower+rng.randrange(5))
        for i in range(rng.randrange(1,10)):
            u,v=rng.sample(range(d),2)
            graph.arc(u,v,rng.randrange(-3,4))
        allowed=[x for x in product(*(range(a,b+1)for a,b in graph.raw))
                 if all(x[j]-x[i]<=c for i,j,c in graph.arcs)]
        try:graph.tighten()
        except Empty:
            assert not allowed;bad+=1;continue
        assert allowed;ok+=1
        assert tuple(graph.L)==tuple(map(min,zip(*allowed)))
        assert tuple(graph.U)==tuple(map(max,zip(*allowed)))
        for _ in range(7):
            weights=[rng.randrange(-5,6)for k in range(d)]
            val=graph.maximize(weights,13)
            assert tuple(val.x)in allowed
            assert max(13+sum(p*v for p,v in zip(weights,x))for x in allowed)==val.value
            queries+=1
    assert ok>70 and bad>70
    return ok,bad,queries

def toy():
    # Table dates are 697..700. Enumerate recorded and actual days directly
    # per labeled member, then filter the aggregate recorded ranks.
    rng=random.Random(136701)
    count=empty=found=support=profiles=0
    for lag,gap,m in product((0,1),(0,1),(1,2)):
        def possibilities(s):
            for a,b in product(range(697,701),repeat=2):
                if b<a or (not s and b!=a):continue
                for c,d in product(range(a-lag,a+1),range(b-lag,b+1)):
                    if (s and d>=c+gap)or(not s and c==d):
                        yield (s,a,b,c,d)
        mats=list(possibilities(1));other=list(possibilities(int(m==2)))
        pairs=list(product(mats,other))
        count+=len(pairs)
        def ranks(s,k):
            return sorted(x[2 if k=='T'else 1]for x in s if x[0]or k in 'TU')
        for z in range(12):
            center=rng.choice(pairs);bands={}
            for k in 'TUMR':
                bins=[]
                for x in ranks(center,k):
                    a,b=(x,x)if z%3==0 else (max(697,x-rng.randrange(3)),min(700,x+rng.randrange(3)))
                    bins.append((a,b))
                bands[k]=bins
            if z%3==0:
                x=bands['M'][0][0]
                bands['R'][0]=(697 if x!=697 else 699,697 if x!=697 else 699)
            valid=[p for p in pairs if all(a<=v<=b for k in bands
                     for v,(a,b) in zip(ranks(p,k),bands[k]))]
            try:actor=Arm(2,m,bands,d=lag,gap=gap)
            except Empty:
                assert not valid;empty+=1;continue
            assert valid;found+=1
            for h,j,t in product([698,700],[-2,-1,0,1,2],[-1,0,1]):
                v=actor.support(j,t,h)
                assert max(sum(j*min(r[3],h)+t*min(r[4],h)for r in s)for s in valid)==v[0]*j+v[1]*t
                support+=1
            for k,early in product((3,4),(True,False)):
                v,ok=envelope(actor,k==3,early)
                dist=[sorted(t[k]-181 for t in p)for p in valid]
                assert v==list(map(min if early else max,zip(*dist))) and ok==(v in dist)
                profiles+=1
    # Total deaths and juvenile exits cannot be paired independently once
    # any death without maturation must use the same date on both clocks.
    bad={'T':[(698,698),(700,700)], 'U':[(697,697),(699,699)],
         'M':[(697,697)],'R':[(697,697)]}
    assert all(x[0]<=y[0]for x,y in zip(bad['U'],bad['T']))
    try:Arm(2,1,bad)
    except Empty:pass
    else:raise AssertionError('forgot shared death before maturation')
    assert empty and found
    return count,empty,found,support,profiles

def swaps():
    rng=random.Random(72640)
    tally=0
    for _ in range(130):
        hn,cn=rng.randrange(1,6),rng.randrange(1,6)
        hj=[rng.randrange(0,11)for _ in range(hn)]
        cj=[rng.randrange(0,11)for _ in range(cn)]
        ha=[rng.randrange(0,8)for _ in range(hn)]
        ca=[rng.randrange(0,8)for _ in range(cn)]
        op=Swap(hj,cj)
        for a,b in product([0,1],repeat=2):
            for r in [F(0),F(1,2),F(3,4)]:
                h=[(r.denominator-r.numerator)*x-r.numerator*y for x,y in zip(hj,ha)]+[-r.numerator*519]*a
                c=[(r.denominator-r.numerator)*x-r.numerator*y for x,y in zip(cj,ca)]+[(r.denominator-r.numerator)*519]*b
                brute=F(sum(sum(sel)>=sum(h)for sel in combinations(h+c,len(h))),comb(len(h)+len(c),len(h)))
                bound=op.p(a,b,r,sum(ha))
                assert brute<=bound and (r!=0 or brute==bound)
                tally+=1
    return tally
def calendar():
    n=0
    for a,b in combinations(range(6),2):
        for c,d in combinations(range(6),2):
            for p,q in combinations_with_replacement(range(6),2):
                holding_t=any(all(a<t-z<=b for z in range(p,q+1)) for t in range(c+1,d+1))
                holding_m=any(all(c<m+z<=d for z in range(p,q+1)) for m in range(a+1,b+1))
                assert (holding_t and holding_m)==(c-b<p and q<d-a and q-p<min(b-a,d-c))
                n+=1
    return n

if __name__=='__main__':
    print('PASS signed graph (feasible, infeasible, prices)',graph_test(),flush=True)
    print('PASS labeled pairs, impossible boxes, feasible boxes, prices, envelopes',toy(),flush=True)
    print('PASS full label shuffles',swaps(),flush=True)
    print('PASS interval equivalences',calendar())

