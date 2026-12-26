"""Independent checks of the two-panel formula and applications.

Re-derive all empirical bounds with the integer optimizer, not the rank
formula. Test the local formula on arbitrary labeled trajectories on a
three-date grid, including boxes that have no feasible pairing.
"""
from pathlib import Path
import json, sys
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement as cwr, product
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'code'))
from stages import intervals,clocks,read
from analysis import missing,missing_support
import two

def check_all():
    data=read(ROOT/'results/two.csv')
    cert=json.loads((ROOT/'certificates/two.json').read_text())
    assert len(data)==72 and len(cert)==24
    def rival(g,mode,rad):
        methods=[('reference.csv','base'),('reference.csv','outer'),
                 ('reference.csv','piecewise'),('second.csv','base')]
        if mode=='reference':
            methods=methods[:1]
        info=[intervals(g,rad,model='loose',file=f,axis=a) for f,a in methods]
        return {s:[(min(lows),max(highs)) for w in zip(*(x[s] for x in info),strict=True)
                    for lows,highs in [zip(*w)]] for s in ('T','U')}

    n=0
    for name,blocks in cert.items():
        rad,mode,lag,family=name.split('/')
        d=int(lag)
        arm={}
        for label in ['H','C']:
            code=family+label
            b=rival(code,mode,int(rad))
            arm[label]=clocks(code,b,d=d,unknown_m=True)
            for kind,path in blocks[label].items():
                check(path,b,d,d,181,700)
                n+=1
        H,C=arm['H'],arm['C']
        for k in (0,1,2):
            row,=[r for r in data if (r['px'],r['scale'],r['lag'],r['series'],int(r['k']))==
                   (rad,mode,lag,family,k)]
            actual=missing(H,C,k,519)
            assert F(row['min_total'])==actual['min_total']>0
            assert F(row['share'])==actual['share']==F(row['clipped_share'])
            for r in [F(0),F(1,2),F(9,10),F(1)]:
                h=missing_support(H,1,-r.denominator,r.numerator,k,519)
                c=missing_support(C,-1,-r.denominator,r.numerator,k,519)
                value=h[0]-c[0]-r*(h[1]-c[1])
                assert value==F(row['corner_pre'])-r*F(row['corner_total'])
            def at(s,corner,i,amount):
                p=blocks[s][corner]
                return F(sum(z[i] for z in p)+amount*k,len(p)+k)
            assert at('H','low',2,181)-at('C','high',2,700)==F(row['corner_pre'])
            assert at('H','low',3,700)-at('C','high',3,700)==F(row['corner_total'])
            assert at('H','earliest_death',3,181)-at('C','low',3,700)==F(row['min_total'])
    print('PASS all 72 ratio limits, 288 separate score minima and',n,'arm witnesses',flush=True)

def check(path,b,du,dt,e,h):
    for u,d,j,t in path:
        assert e<=u<=d<=h and e<=j<=t<=h and 0<=u-j<=du and 0<=d-t<=dt
    for r,k in enumerate('UT'):
        a=sorted(z[r] for z in path)
        assert all(i<=t<=j for t,(i,j) in zip(a,b[k],strict=True))

@lru_cache(maxsize=None)
def physical(du,dt):
    # Two labeled animals. No enforced alignment across the two ranks.
    options=[(u,v,j,t) for u,v,j,t in product(range(3),repeat=4)
             if u<=v and j<=t and 0<=u-j<=du and 0<=v-t<=dt]
    by_ranks={}
    for p in product(options,repeat=2):
        obs=tuple(sorted(q[0] for q in p)+sorted(q[1] for q in p))
        by_ranks.setdefault(obs,set()).add(tuple(map(sum,zip(*(z[2:] for z in p)))))
    return by_ranks

def enumerate_small():
    feasible=bad=0
    for du,dt in product(range(3),repeat=2):
        histories=physical(du,dt)
        for windows in product(cwr(range(3),2),repeat=4):
            b={'U':list(windows[:2]),'T':list(windows[2:])}
            costs=set()
            for obs,pairs in histories.items():
                if all(l<=z<=u for z,(l,u) in zip(obs,windows,strict=True)):
                    costs.update(pairs)
            try:
                w=two.corners(b,du,dt,e=0)
            except ValueError:
                assert not costs
                bad+=1
                continue
            assert costs
            feasible+=1
            for p in w.values():
                check(p,b,du,dt,0,2)
            sums={key:tuple(map(sum, zip(*(z[2:] for z in p)))) for key,p in w.items()}
            assert all(s in costs for s in sums.values())
            assert min(t for j,t in costs)==sums['earliest_death'][1]
            assert max(t for j,t in costs)==sums['low'][1]
            for a in range(6):
                def score(x):
                    return 5*x[0]-a*x[1]
                assert min(map(score,costs))==score(sums['low'])
                assert max(map(score,costs))==score(sums['high'])
    print('PASS labeled grids',feasible,'feasible',bad,'infeasible',flush=True)

def boundary():
    def profile(j,t):
        return two.corners({'U':[(j,j)],'T':[(t,t)]},0,0,e=0)
    shifted=two.corners({'U':[(1,1)],'T':[(0,2)]},1,0,e=0)
    assert shifted['earliest_death']==[(1,1,0,1)]
    high,low=profile(2,2),profile(0,1)
    assert two.summaries(high,low,0,e=0,h=2)['clipped_share']==1
    assert two.summaries(high,low,0,e=0,h=2)['share']==''
    assert two.summaries(low,high,0,e=0,h=2)['clipped_share']==''
    assert two.summaries(high,high,0,e=0,h=2)['clipped_share']==''
    assert two.summaries(profile(0,2),profile(1,1),0,e=0,h=2)['clipped_share']==0
    # Missing histories, including zero additions in either arm.
    menu=[None,*cwr(range(3),2)]
    def mean(old,extra,a,b):
        rows=[old]+([extra] if extra is not None else [])
        return F(sum(a*j-b*t for j,t in rows),len(rows))
    for x,y in product(menu[1:],repeat=2):
        z=two.summaries(profile(*x),profile(*y),1,e=0,h=2)
        for p in range(5):
            assert min(mean(x,k,4,p)-mean(y,l,4,p) for k,l in product(menu,repeat=2))==4*z['corner_pre']-p*z['corner_total']
        assert min(mean(x,k,0,-1)-mean(y,l,0,-1) for k,l in product(menu,repeat=2))==z['min_total']
    print('PASS ratio domain guards and all one-loss controls',flush=True)

if __name__=='__main__':
    enumerate_small()
    boundary()
    check_all()
