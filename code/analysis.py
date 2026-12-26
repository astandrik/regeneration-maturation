"""Compute certified stage contrasts and joint coverage sensitivity."""
import json,sys
from itertools import product
from fractions import Fraction as F
from pathlib import Path
from stages import (ROOT,N,M,ENTRY,END,arm,variants,ratio,gain,best,write,Empty)
OUT=ROOT/'results'
PRICES={'total':(0,1),'juvenile':(1,0),'post':(-1,1)}

def endpoint(a,b,j,t,h,sign,out=None):
    u,v=gain(a,b,sign*j,sign*t,h,cert=out)
    return j*u+t*v

def summarize(a,b,info,h=700,proof=None,shares=True):
    row=dict(info,h=h)
    for what,(j,t) in PRICES.items():
        for sign,suffix in [(-1,'min'),(1,'max')]:
            key=what+'_'+suffix
            cert=None if proof is None else proof.setdefault(key,{})
            row[key]=endpoint(a,b,j,t,h,sign,cert)
    if shares:
        for high,key in [(False,'ratio_min'),(True,'ratio_max')]:
            cert=None if proof is None else proof.setdefault(key,{})
            row[key]=ratio(a,b,h,high,cert=cert)
    return row

def bounds():
    rows=[];worst=[];certs={}
    for mode,px,e in product(['linked','loose'],[1,3,5,10],'12'):
        arms=[arm(e+k,px,mode) for k in 'HC']
        for h in (365,500,700):
            save=mode=='linked' and px==3 and h==700
            proof=certs.setdefault(e,{}) if save else None
            data=dict(series=e,model=mode,px=px)
            rows.append(summarize(*arms,data,h,proof))
            for a in arms:
                for what,(j,t) in PRICES.items():
                    def price(s):
                        u,v=best(a,j*s,t*s,h)
                        return j*u+t*v
                    worst.append(dict(series=a.series,model=mode,px=px,h=h,
                                      component=what,lo=price(-1),hi=price(1)))
    for mode in ['stack','joint_count','mainplus','separate']:
        for e in '12':
            a,b=[arm(e+k,3,mode)for k in 'HC']
            rows.append(summarize(a,b,dict(series=e,model=mode,px=3)))
    write(OUT/'bounds.csv',rows)
    write(OUT/'arms.csv',worst)
    (ROOT/'certificates/bounds.json').write_text(json.dumps(certs,separators=(',',':'))+'\n')

def missing_support(a,sign,j,t,k,cap):
    """Argmax of sign*(j*J+t*T) in one arm with 0..k unknown histories."""
    assert k>=0 and 0<=cap<=END-ENTRY
    i,z=best(a,j*sign,t*sign)
    vertices=[(ENTRY,ENTRY),(ENTRY,ENTRY+cap),(END-cap,END),(END,END)]
    def score(r):return sign*(j*r[0]+t*r[1])
    x,y=max(vertices,key=score)
    return max(((F(i+num*x,a.n+num),F(z+num*y,a.n+num),num,x,y)
                 for num in (0,k)),key=score)

def missing(a,b,k,cap):
    def query(j,t):
        h,c=missing_support(a,1,j,t,k,cap),missing_support(b,-1,j,t,k,cap)
        return h[0]-c[0],h[1]-c[1],h[2:],c[2:]
    low=query(0,-1)[1]
    ans=dict(min_total=low,share='',gain_J='',gain_T='',add_H='',add_C='')
    if low<=0:return ans
    r=F(1);seen=set()
    while r not in seen:
        seen.add(r)
        x,y,s,t=query(-r.denominator,r.numerator)
        assert y>0
        if x==r*y:
            ans.update(share=r,gain_J=x,gain_T=y,add_H=s[0],add_C=t[0])
            return ans
        r=x/y
    raise AssertionError('fractional cycle')

def error_table():
    rows=[];clocks=[];breaks=[]
    for e,d in product('12',range(5)):
        a,b=[arm(e+k,d=d) for k in 'HC']
        clocks.append(summarize(a,b,dict(series=e,delay=d)))
        for k in range((8 if e=='1'else 3)+1):
            for name,limit in [('pre',0),('pair',{'1':66,'2':43}[e]+d),('all',END-ENTRY)]:
                val=missing(a,b,k,limit)
                rows.append(dict(series=e,delay=d,k=k,scenario=name,cap=limit,**val))
                if name!='all' or val['min_total']<=0:continue
                for p in (F(1,2),F(3,4),F(9,10)):
                    def margin(L):
                        j,t=-p.denominator,p.numerator
                        h=missing_support(a,1,j,t,k,L);c=missing_support(b,-1,j,t,k,L)
                        return (h[0]-c[0])-p*(h[1]-c[1])
                    lo=-1;hi=END-ENTRY+1
                    while hi-lo>1:
                        mid=(lo+hi)//2
                        if margin(mid)<0:hi=mid
                        else:lo=mid
                    safe=margin(lo)if lo>=0 else ''
                    fail=margin(hi)if hi<=END-ENTRY else ''
                    assert (safe==''or safe>=0)and(fail==''or fail<0)
                    breaks.append(dict(series=e,delay=d,k=k,p=p,first_below=hi if fail!=''else 'none',
                                       prev_margin=safe,next_margin=fail))
    write(OUT/'missing.csv',rows)
    write(OUT/'delays.csv',clocks)
    write(OUT/'thresholds.csv',breaks)

def check_reference(ref):
    """External, optional comparison AFTER solving. No import of the old solver."""
    from stages import read
    def ix(f,*keys):return {tuple(z[k]for k in keys):z for z in read(f)}
    def mode(z):return 'linked' if z['mode']=='linked' else 'loose'
    a=ix(OUT/'arms.csv','series','model','h','px','component')
    b=ix(OUT/'bounds.csv','series','model','h','px')
    c=ix(OUT/'missing.csv','series','delay','k','scenario')
    z=ix(OUT/'thresholds.csv','series','delay','k','p')
    count=[0]*5
    for r in read(ref/'exact/recheck.csv'):
        v=a[r['series'],mode(r),r['T'],r['px'],r['outcome']]
        assert [v['lo'],v['hi']]==[r['minimum'],r['maximum']],(r,v)
        count[0]+=2
    for r in read(ref/'exact/shares.csv'):
        v=b[r['exp'],mode(r),r['horizon'],r['px']]
        assert F(v['ratio_max'if int(r['maximum'])else 'ratio_min'])==F(r['ratio']),(r,v)
        count[1]+=1
    for r in read(ref/'coverage/joint.csv'):
        for m in ['pre','pair','all']:
            w=c[r['experiment'],r['delay'],r['k'],m]
            assert F(r['lower_total'])==F(w['min_total']),(r,w)
            assert r[m]==w['share'],(r,w)
            count[2]+=1
    for r in read(ref/'coverage/breakpoints.csv'):
        w=z[r['experiment'],'0',r['k'],r['threshold']]
        assert w['first_below']==r['first_below'],(r,w)
        count[3]+=1
    for r in read(ref/'coverage/ordered.csv'):
        w=ix(OUT/'delays.csv','series','delay')[r['experiment'],r['lag']]
        assert F(w['ratio_min'])==F(r['minimum_share'])
        for name,old in [('post_min','post_lo'),('post_max','post_hi')]:
            assert abs(float(F(w[name]))-float(r[old]))<1e-10
        count[4]+=1
    assert count==[576,96,195,33,10],count
    print('PASS original endpoints, fractions, delay/coverage cells, breakpoints and delays',count)
if __name__=='__main__':
    bounds()
    error_table()
    print('PASS exact support, joint lost observations and registration delay',flush=True)
    if len(sys.argv)==2:check_reference(Path(sys.argv[1]))

