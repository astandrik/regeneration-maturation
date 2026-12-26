"""Equal-input comparison of joint and relaxed bounds on the mature residual."""
from fractions import Fraction as F
from math import ceil,floor
from stages import N,M,ENTRY,END,DAYS,ROOT,read,write,across,intervals,middle,Empty
from graph import Potentials
import json

def model(g,b,unlock=False,gap=0):
    p=Potentials()
    n,m=N[g],M[g]
    cells={}
    for field,num in [('G',m),('B',m),('X',n-m),('Y',n-m)]:
        if field=='Y'and not unlock:
            cells[field]=cells['X']
            continue
        negative=field in 'XY'
        v=cells[field]=[p.node((field,t),-num if negative else 0,0 if negative else num)for t in DAYS]
        for i,j in zip(v,v[1:]):
            if negative:p.arc(i,j)
            else:p.arc(j,i)
        p.bound(v[-1],-num if negative else num,-num if negative else num)
    G,B,X,Y=(cells[k]for k in 'GBXY')
    for k in range(len(DAYS)):
        # X and Y are negative counts of exits and deaths in the early class.
        if unlock:p.arc(Y[k],X[k])
        if k<gap:p.bound(B[k],0,0)
        else:p.arc(G[k-gap],B[k])
    for key,z in b.items():
        for i,(l,h)in enumerate(across(z)):
            if key=='T':p.pair(Y[i],B[i],l,h)
            elif key=='U':p.pair(X[i],G[i],l,h)
            else:p.bound(G[i],l,h)
    p.tighten()
    return p,cells

def solve(g,b,unlock,gap,h,only_maturers=False):
    p,c=model(g,b,unlock,gap)
    w=[0]*len(p.L)
    sgn=1 if g=='1H'else -1
    for k in range(h-ENTRY):
        for field,sign in [('G',1),('B',-1),('X',-1),('Y',1)]:
            if not only_maturers or field in 'GB':
                w[c[field][k]]+=sign*sgn
    sol=p.maximize(w)
    def lst(k):
        times=[];j=-1 if k in 'XY'else 1
        for i,t in enumerate(DAYS):
            count=sol.x[c[k][i]]*j
            assert len(times)<=count
            times+=[t]*(count-len(times))
        return times
    a={k:lst(k)for k in c}
    assert all(x<=y for x,y in zip(a['X'],a['Y'],strict=True))
    assert all(x+gap<=y for x,y in zip(a['G'],a['B'],strict=True))
    if not unlock:assert a['X']==a['Y']
    U=sorted(a['X']+a['G']);T=sorted(a['Y']+a['B'])
    for k,reg in b.items():
        v={'U':U,'T':T,'R':a['G'],'M':a['G']}[k]
        assert all(l<=t<=r for t,(l,r)in zip(v,reg,strict=True))
    price=sum(min(t,h)-min(u,h)for t,u in zip(T,U))
    phantom=sum(min(t,h)-min(u,h) for u,t in zip(a['X'],a['Y']))
    if only_maturers:
        price-=phantom
    assert price==sgn*sol.value
    return price,phantom,a

def main():
    rows=[];proof={}
    for file,px,use,gap in [('reference',3,False,0),('reference',3,True,0),('reference',3,True,1),
              ('second',3,False,0),('second',3,True,0),('reference',1,False,0),
              ('reference',5,False,0),('reference',10,False,0)]:
        for h in (365,700):
            for unlock in [0,1]:
                limits={}
                for g in ['1C','1H']:
                    b=intervals(g,px=px,file=file+'.csv')
                    allpaths=[]
                    for bounds in (middle(b,g)if use else [b]):
                        try:allpaths.append(solve(g,bounds,unlock,gap,h))
                        except Empty:continue
                    sign=1 if g=='1H'else -1
                    limits[g]=max(allpaths,key=lambda y:sign*y[0])
                (w,p,u),(v,q,t)=limits['1C'],limits['1H']
                upper=F(v,36)-F(w,38)
                if not unlock:assert p==q==0
                row=dict(reader=file,px=px,medians=int(use),gap=gap,h=h,
                         shared=1-unlock,Hmax=v,Cmin=w,residual_hi=upper,days=float(upper),
                         H_early_lag_on_witness=q,C_early_lag_on_witness=p)
                proof[str(len(rows))]=dict(C=u,H=t)
                rows.append(row)
    write(ROOT/'results/lock.csv',rows)
    (ROOT/'certificates/lock.json').write_text(json.dumps(proof,separators=(',',':'))+'\n')
    assert rows[0]['residual_hi']==F(-449,684)
    assert rows[1]['residual_hi']==F(1787,684)
    print('PASS same rank restrictions, shared or ordered early dates,',len(rows),'comparisons')

if __name__=='__main__':main()

