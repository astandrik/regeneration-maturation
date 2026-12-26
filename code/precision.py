"""Conditional precision with exact dates available for selected events.

This diagnostic presumes a disclosed paired visit ledger. No common duration
assumption is imposed, and the possible latent event times form a product.
"""
from calendar_check import prior,visit
from stages import ROOT,MED,read,write,intervals
from reversal import common_bands
from fractions import Fraction as F
from itertools import product

def patterns(g,b):
    """Count feasible sorted visit pairs by number of three-day intervals."""
    last={(0,0,0,0):1}
    for i in range(16):
        lo=max(b[k][i][0]for k in 'UMR');hi=min(b[k][i][1]for k in 'UMR')
        x,y=b['T'][i];fresh={}
        for m in range(lo,hi+1):
            if not visit(g,m):continue
            for d in range(max(m+1,x),y+1):
                if not visit(g,d):continue
                for (a,c,t,w),mult in last.items():
                    if m<a or d<c:continue
                    if i==8 and (m+a!=2*MED[g][1]or d+c!=2*MED[g][0]):continue
                    key=m,d,t+int(m-prior(m)==3),w+int(d-prior(d)==3)
                    fresh[key]=fresh.get(key,0)+mult
        last=fresh
    counts={}
    for (_,_,m,t),value in last.items():
        counts[m,t]=counts.get((m,t),0)+value
    return counts

def budget(n,shorts,width):
    """Fewest exact records for diameter <= width. Each arm has size 16."""
    return min(k for k in range(n+1)
               if 3*(n-k)+max(0,n-k-shorts)<=width*16)

def main():
    out=[];clocks=[];front=[]
    cert=read(ROOT/'certificates/reversal.csv')
    for case in ['base3','all6','base5','base10']:
        arm={g:patterns(g,common_bands(g,6)if case=='all6'else intervals(g,int(case[4:])))
             for g in ['2C','2H']}
        assert all(arm[g]for g in arm)
        for fixed in ['T','M','neither']:
            n=64 if fixed=='neither'else 32
            def short(x):return x[0]if fixed=='T'else x[1]if fixed=='M'else sum(x)
            variants=[short(c)+short(h)for c,h in product(arm['2C'],arm['2H'])]
            for w in [1,2,4]:
                req=[budget(n,i,w)for i in variants]
                out.append(dict(case=case,fixed=fixed,goal=w,remaining=n,
                         C_lists=sum(arm['2C'].values()),H_lists=sum(arm['2H'].values()),
                         fewest_short=min(variants),most_short=max(variants),
                         min_reveals=min(req),max_reveals=max(req)))
            if case not in ['base3','all6']:continue
            lows=[];uppers=[];costs=[]
            for group in ['2H','2C']:
                rows=[r for r in cert if r['scenario']==case and r['arm']==group]
                assert len(rows)==16
                low=high=0
                for z in rows:
                    x={}
                    for key in ['M','T']:
                        a,b=int(z['prev_'+key]),int(z['obs_'+key])
                        if fixed==key:
                            x[key]=[F(int(z['same_'+key]))-F(1,2)]*2
                        else:
                            x[key]=a,b
                            costs.append(b-a)
                    low+=x['T'][0]-x['M'][1];high+=x['T'][1]-x['M'][0]
                lows.append(low);uppers.append(high)
            L=F(lows[0]-uppers[1],16);U=F(uppers[0]-lows[1],16)
            assert U-L==F(sum(costs),16)
            assert costs.count(3) in variants
            clocks.append(dict(case=case,fixed=fixed,lower_open=L,upper_open=U,
                           width=U-L,short=costs.count(3),long=costs.count(4)))
            for k in range(n+1):
                left=sorted(costs,reverse=True)[k:]
                front.append(dict(case=case,fixed=fixed,revealed=k,diameter=F(sum(left),16)))
    write(ROOT/'results/precision.csv',out)
    write(ROOT/'results/paired.csv',clocks)
    write(ROOT/'results/precision_curve.csv',front)
    print('PASS unknown dates, exact-clock observations and ranked grid budgets')
if __name__=='__main__':main()
