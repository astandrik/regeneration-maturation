"""Reassignment tails for pointwise sharp nulls. No model for missing outcomes.
All ages are post-entry day counts. No inference about population share.
"""
from pathlib import Path
from collections import Counter
from math import comb
from itertools import product
from fractions import Fraction as F
from bisect import bisect_left
from functools import lru_cache
from stages import (ROOT,N,END,ENTRY,arm,write,counts_to_days,read)

def reached(p):
    g=[[] for _ in range(p.nthresholds)]
    for a,b in p.requires:g[a].append(b)
    @lru_cache(None)
    def closure(k):
        u=[k];seen={k}
        while u:
            for v in g[u.pop()]:
                if v not in seen:
                    seen.add(v)
                    u.append(v)
        return seen
    return closure

def greatest(p,i,j,closure):
    """Largest x_i - x_j. Test each possible x_i by least forced closure."""
    a=p.L[j]
    if p.L[i]==p.U[i]or p.L[j]==p.U[j]:return p.U[i]-a
    ans=p.L[i]-a
    for k in range(p.L[i]+1,p.U[i]+1):
        included=closure(p.off[i]+k)
        q=a
        while q<p.U[j]and p.off[j]+q+1 in included:q+=1
        ans=max(ans,k-q)
    return ans

def envelope(actor,jtype,earliest):
    v=actor.real
    p=actor.net;closure=reached(p)
    k='A'if jtype else 'B'
    nums=[greatest(p,i,j,closure) if earliest else -greatest(p,j,i,closure)
          for i,j in zip(v[k],v['Z'])]
    dates=counts_to_days(nums)
    direction= -1 if earliest else 1
    witness=actor.support(direction*int(jtype),direction*int(not jtype))
    exact=(sum(dates)==witness[0 if jtype else 1])
    assert len(dates)==actor.n
    return [u-ENTRY for u in dates],exact

def subsets(vals):
    """Coefficient tables of product (1 + v z^age)."""
    t=[{0:1}]+[{}for _ in vals]
    for i,w in enumerate(vals):
        for j in range(i+1,0,-1):
            old,new=t[j-1],t[j]
            for x,c in old.items():new[x+w]=new.get(x+w,0)+c
    for j,r in enumerate(t):assert sum(r.values())==comb(len(vals),j)
    return t

class Swap:
    def __init__(self,h,c):
        self.h=h;self.c=c
        self.left=subsets(h)
        self.right=[]
        for m in subsets(c):
            z=sorted(m);cdf=[0]
            for x in z:cdf.append(cdf[-1]+m[x])
            self.right.append((z,cdf))
        self.cache={}

    def pairs(self,a,b,budget):
        # Count sum(H_a) - sum(C_b) <= budget.
        ix=(a,b,budget)
        if ix in self.cache:return self.cache[ix]
        keys,cdf=self.right[b]
        n=sum(mult*(cdf[-1]-cdf[bisect_left(keys,s-budget)])
              for s,mult in self.left[a].items())
        self.cache[ix]=n
        return n

    def p(self,nh=0,nc=0,r=F(0),mature_sum=0,adult_cap=END-ENTRY):
        """Extra H assigned J=0 and T=adult_cap, extra C assigned T=J=span."""
        assert 0<=r<1 and mature_sum>=0 and 0<=adult_cap<=END-ENTRY
        count=size=0
        for i,j in product(range(nh+1),range(nc+1)):
            mult=comb(nh,i)*comb(nc,j)
            for a in range(len(self.h)+1):
                b=a+i-j
                if not 0<=b<=len(self.c):continue
                maxadult=min(mature_sum,a*(END-ENTRY))+i*adult_cap
                budget=(r.numerator*maxadult)//(r.denominator-r.numerator)+j*(END-ENTRY)
                size+=mult*comb(len(self.h),a)*comb(len(self.c),b)
                count+=mult*self.pairs(a,b,budget)
        assert size==comb(len(self.h)+len(self.c)+nh+nc,len(self.h)+nh)
        return F(count,size)

def diagnostics(groups,tag,save_ranks):
    a,b=groups
    h0,c0=0,0
    jh,th=a.support(-1,1)
    post=th-jh
    for metric in ['T','J']:
        u=metric=='J'
        h,exh=envelope(a,u,True)
        c,exc=envelope(b,u,False)
        for label,v,sharp in [('H',h,exh),('C',c,exc)]:
            save_ranks.append(dict(**tag,metric=metric,group=label,attainable=int(sharp),
                                   ages=' '.join(str(i+ENTRY)for i in v)))
        swap=Swap(h,c)
        for k in [0,1,2]:
            for r in ([F(0),F(1,2),F(3,4),F(9,10)]if u else [F(0)]):
                cells=[(swap.p(ii,jj,r,post),ii,jj)for ii,jj in product(range(k+1),repeat=2)]
                prob,ii,jj=max(cells)
                yield dict(**tag,score=metric if not r else 'J-rT',threshold=r,k=k,
                           exact=int(r==0 and exh and exc),h_lost=ii,c_lost=jj,
                           numerator=prob.numerator,denominator=prob.denominator,
                           tail=float(prob),post_bound=post)

def main():
    rows=[];ranks=[]
    for e in '12':
        for file,px,d,mode in [('reference.csv',3,0,'linked'),('second.csv',3,0,'linked'),
                        ('reference.csv',3,4,'linked'),('reference.csv',10,0,'linked'),
                        ('reference.csv',3,0,'loose')]:
            actors=[arm(e+l,px,model=mode,file=file,d=d)for l in 'HC']
            tag=dict(series=e,reader=file,px=px,delay=d,model=mode)
            rows.extend(diagnostics(actors,tag,ranks))
    write(ROOT/'results/reassignment.csv',rows)
    write(ROOT/'results/envelopes.csv',ranks)
    print('PASS',len(rows),'tails and bounds,',sum(x['attainable']for x in ranks),'of',len(ranks),'daywise envelopes attainable')
    for a in rows:
        if a['reader']=='reference.csv'and a['px']==3 and a['delay']==0 and a['model']=='linked' and a['k']<2:
            print(a['series'],a['score'],a['threshold'],a['k'],a['exact'],'%.7g'%a['tail'])
if __name__=='__main__':main()

