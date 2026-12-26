"""Ordered event layers. All optimization arithmetic is integral."""
import csv
import itertools
import math
from fractions import Fraction as F
from pathlib import Path
from graph import Potentials, Empty

ROOT=Path(__file__).resolve().parents[1]
N={'1C':38,'1H':36,'2C':16,'2H':16}
M={'1C':29,'1H':16,'2C':16,'2H':16}
MED={'1C':(291,291),'1H':(F(885,2),471),'2C':(282,279),'2H':(415,412)}
ENTRY=181
END=700
DAYS=range(ENTRY,END+1)
def read(p):
    with Path(p).open()as f:return list(csv.DictReader(f))

def write(p,rows):
    p=Path(p)
    p.parent.mkdir(exist_ok=True,parents=True)
    with p.open('w',newline='')as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

def intervals(series,px=3,model='linked',file='reference.csv',axis='base'):
    """T death, U first exit, M maturation panel, R cumulative maturation in S1."""
    keep={'linked':'TUMR','stack':'TUR','loose':'TU','separate':'TM','death':'T',
          'exit':'U','joint_count':'TU','mainplus':'TUM'}[model]
    bins={k:[]for k in keep}
    for row in read(ROOT/'inputs'/file):
        k=row['kind']
        if row['series']!=series or k not in keep:continue
        assert int(row['rank'])==len(bins[k])+1
        flag=row['reading']
        if flag=='covered':
            bins[k].append((ENTRY,END))
            continue
        day,scale=F(row['day']),F(row['days_per_px'])
        if series[0]=='2'and k=='T':
            x=F(row['px'])
            if axis=='outer': day,scale=300+(x-F(467,2))*F(5,7),F(5,7)
            elif axis=='piecewise'and x>F(737,2):
                day,scale=400+(x-F(737,2))*F(20,29),F(20,29)
        width=1+scale*(F(px)+(2 if flag in {'first','thin','edge'}else 0))
        bins[k].append((max(ENTRY,math.ceil(day-width)),END if flag=='edge' else min(END,math.floor(day+width))))
    for k,v in bins.items():
        assert len(v)==(N[series]if k in 'TU'else M[series])
    return bins

def middle(bands,series):
    """Disjoint boxes imposing exact empirical medians when available."""
    import copy
    options=[]
    for k,z in zip('TM',MED[series]):
        if k not in bands: continue
        n=len(bands[k])
        i,j=(n-1)//2,n//2
        a,b=bands[k][i];c,d=bands[k][j]
        s=int(2*z)
        options.append([(k,i,v,j,s-v)for v in range(max(a,s-d),min(b,s-c,s//2)+1)
                        if i!=j or 2*v==s])
    for path in itertools.product(*options):
        b=copy.deepcopy(bands)
        for k,i,v,j,u in path:b[k][i]=(v,v);b[k][j]=(u,u)
        yield b

def across(vs):
    """Rank intervals to CDF count intervals, with no prior ordering required."""
    n=len(vs)
    lower=[0]*(END+1);upper=[n]*(END+1)
    for rank,(lo,hi)in enumerate(vs,1):
        if hi<lo:raise Empty('negative width')
        lower[hi]=max(lower[hi],rank)
        upper[lo-1]=min(upper[lo-1],rank-1)
    for t in range(1,END+1):lower[t]=max(lower[t],lower[t-1])
    for t in range(END-1,-1,-1):upper[t]=min(upper[t],upper[t+1])
    return [(lower[t],upper[t])for t in DAYS]

def counts_to_days(v):
    y=[]
    for t,n in zip(DAYS,v,strict=True):
        assert len(y)<=n
        y.extend([t]*(n-len(y)))
    return y

def clocks(series,bands,d=0,gap=0,cap=None,recorded_gap=0,
           recorded_cap=None,unknown_m=False):
    return Arm(N[series],N[series]if unknown_m else M[series],bands,d,gap,cap,
               recorded_gap,recorded_cap,series)

class Arm:
    """Sample of n with m maturations. Z denotes minus the count of early deaths."""
    def __init__(self,n,m,bands,d=0,gap=0,cap=None,recorded_gap=0,recorded_cap=None,series='toy',extra=()):
        if not (0<=m<=n and n>0 and d>=0 and gap>=0):raise ValueError('bad model')
        self.n,self.m,self.bands,self.d,self.series=n,m,bands,d,series
        self.cache={}
        self.gap,self.cap=gap,cap
        self.rgap,self.rcap=recorded_gap,recorded_cap
        p=self.net=Potentials()
        def layer(flag):
            v={}
            for k,count in [('A',m),('B',m),('Z',n-m)]:
                v[k]=[p.node((flag,k,t),0,count) if k!='Z' else p.node((flag,k,t),-count,0) for t in DAYS]
                for i,j in zip(v[k],v[k][1:]):
                    if k=='Z':p.arc(i,j)
                    else:p.arc(j,i)
                final=count if k!='Z' else -count
                p.bound(v[k][-1],final,final)
            return v
        def le_shift(x,y,lag):
            # x(t) <= y(t+lag), cumulative counts before entry are zero.
            for t,a in enumerate(x):
                if t+lag<0:p.bound(a,0,0)
                else:p.arc(y[min(t+lag,len(y)-1)],a)
        def lengths(v,lo,hi):
            le_shift(v['B'],v['A'],-lo)
            if hi is not None:le_shift(v['A'],v['B'],hi)
        self.rec=r=layer('rec')
        lengths(r,recorded_gap,recorded_cap)
        for kind,vs in bands.items():
            assert len(vs)==(n if kind in 'TU' else m)
            for i,(a,b) in enumerate(across(vs)):
                if kind=='T':p.pair(r['Z'][i],r['B'][i],a,b)
                elif kind=='U':p.pair(r['Z'][i],r['A'][i],a,b)
                elif kind in 'MR':p.bound(r['A'][i],a,b)
                else:raise ValueError(kind)
        self.real=h=layer('actual') if d else r
        lengths(h,gap,cap)
        if d:
            for k in r:
                if k=='Z':
                    for i,v in enumerate(h[k]):
                        p.arc(r[k][i],v)
                        p.arc(v,r[k][min(i+d,len(DAYS)-1)])
                else:
                    le_shift(r[k],h[k],0)
                    le_shift(h[k],r[k],d)
        self.extra=tuple(extra)
        for kind,date,lo,hi in extra:
            assert kind in ('J','T') and ENTRY<=date<END
            i=date-ENTRY
            p.pair(h['Z'][i],h['A' if kind=='J' else 'B'][i],lo,hi)
        p.tighten()

    def refinements(self,kind,day,rank):
        """Disjoint cover according as actual rank 'rank' occurs by 'day' or later."""
        for lo,hi in ((rank,self.n),(0,rank-1)):
            try:
                yield Arm(self.n,self.m,self.bands,self.d,self.gap,self.cap,
                     self.rgap,self.rcap,self.series,self.extra+((kind,day,lo,hi),))
            except Empty:
                continue

    def support(self,j,t,h=END,*,cert=None,side='actual'):
        """Maximize j times total pre days plus t times total lived days."""
        assert ENTRY<=h<=END and type(j)is int and type(t)is int
        key=(j,t,h,side)
        if cert is None and key in self.cache:return self.cache[key]
        w=[0]*len(self.net.L)
        v=self.real if side=='actual' else self.rec
        for r in range(h-ENTRY):
            w[v['Z'][r]]+=j+t
            w[v['A'][r]]-=j
            w[v['B'][r]]-=t
        j0=self.n*h*(j+t)
        z=self.net.maximize(w,j0,cert)
        hist=self.decode(z.x)
        a,b=totals(hist,h,side)
        assert a*j+b*t==z.value
        if cert is not None:
            cert.update(j=j,t=t,h=h,clock=side,pre=a,lived=b,value=z.value,
                        history=hist)
        self.cache[key]=(a,b)
        return a,b

    def decode(self,x):
        def extract(v):
            return {k:counts_to_days([(-1 if k=='Z'else 1)*x[i]for i in v[k]])for k in v}
        r=extract(self.rec);h=extract(self.real)
        path=[]
        for group in (r,h):
            assert len(group['Z'])==self.n-self.m and len(group['A'])==len(group['B'])==self.m
        for a,b in zip(r['Z'],h['Z'],strict=True):path.append((0,a,a,b,b))
        for a,b,c,e in zip(r['A'],r['B'],h['A'],h['B'],strict=True):path.append((1,a,b,c,e))
        self.validate(path)
        return path

    def validate(self,path):
        assert len(path)==self.n and sum(entry[0]for entry in path)==self.m
        for m,a,b,c,e in path:
            assert m in (0,1)and all(type(v)is int and ENTRY<=v<=END for v in (a,b,c,e))
            assert 0<=a-c<=self.d and 0<=b-e<=self.d
            if m:
                assert b-a>=self.rgap and e-c>=self.gap
                assert self.rcap is None or b-a<=self.rcap
                assert self.cap is None or e-c<=self.cap
            else:assert a==b and c==e
        for k,date,lo,hi in self.extra:
            assert lo<=sum(x[3 if k=='J' else 4]<=date for x in path)<=hi
        for k,bins in self.bands.items():
            s=sorted(z[2 if k=='T'else 1] for z in path if k in 'TU' or z[0])
            assert all(l<=v<=u for v,(l,u)in zip(s,bins,strict=True)),k

def totals(hist,h=END,side='actual'):
    i=3 if side=='actual' else 1
    return tuple(sum(min(v[k],h)for v in hist) for k in [i,i+1])

def variants(series,px=3,model='linked',file='reference.csv',axis='base',
             medians=False,**kwargs):
    z=intervals(series,px,model,file,axis)
    for bins in (middle(z,series) if medians else [z]):
        try:yield clocks(series,bins,unknown_m=model in ('loose','death','exit'),**kwargs)
        except Empty:continue

def arm(*args,**kwargs):
    found=list(variants(*args,**kwargs))
    if len(found)!=1:raise Empty(('non-unique or empty',args,len(found)))
    return found[0]

def best(a,j,t,h=END,cert=None):
    if isinstance(a,Arm):return a.support(j,t,h,cert=cert)
    if not a:raise Empty('no compatible box')
    assert cert is None
    return max((q.support(j,t,h)for q in a),key=lambda v:j*v[0]+t*v[1])

def gain(a,b,j,t,h=END,cert=None):
    if cert is not None:cert.update(H={},C={})
    z=best(a,j,t,h,None if cert is None else cert['H'])
    y=best(b,-j,-t,h,None if cert is None else cert['C'])
    n=lambda u:u.n if isinstance(u,Arm) else u[0].n
    return tuple(F(v,n(a))-F(w,n(b))for v,w in zip(z,y))

def ratio(a,b,h=END,high=False,cert=None):
    """Optimize the fractional objective by exact residual support queries."""
    if gain(a,b,0,-1,h)[1]<=0:raise ValueError('gain not guaranteed positive')
    r=F(1);sgn=1 if high else -1
    seen=set()
    while r not in seen:
        seen.add(r)
        j,t=gain(a,b,sgn*r.denominator,-sgn*r.numerator,h,cert=cert)
        assert t>0
        if j==r*t:
            if cert is not None:cert.update(share=str(r),gain_J=str(j),gain_T=str(t),steps=len(seen))
            return r
        r=j/t
    raise RuntimeError('repeated ratio')

