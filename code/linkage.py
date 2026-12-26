"""Ablation on identical bands. This uses daily count enumeration, not a graph cut."""
import itertools
from fractions import Fraction as F
from stages import intervals,across,M,N,DAYS,ROOT,write,read

def forward(g,px=3,h=365,model='linked',file='reference.csv',axis='base'):
    b=intervals(g,px,model,file,axis)
    v={k:across(z) for k,z in b.items()}
    n=N[g];m=M[g] if model not in ['loose']else n
    modes=['point','ordered','no_X','no_B','joint'] if model in ['linked','stack'] else ['joint']
    scores={case:{(0,0,0):(0,0)}for case in modes}
    for k,t in enumerate(DAYS):
        lim=lambda lab: v[lab][k]if lab in v else(0,m)
        l,u=lim('T');i,j=lim('U');s,f=lim('M');r,w=lim('R')
        lower=max(s,r);upper=min(w,f)
        available=[]
        for U,V in itertools.product(range(i,j+1),range(l,u+1)):
            if V>U:continue
            for G in range(max(lower,U-(n-m),U-V),min(upper,U)+1):
                available.append((U,V,G))
        for c in modes:
            new={}
            points=scores[c]
            if c=='point':
                lo=min(a for a,b in points.values())
                hi=max(b for a,b in points.values())
            for U,V,G in available:
                price=(U-V) if t<h else 0
                if c!='point':
                    prior=[z for (u0,v0,g0),z in points.items() if u0<=U and v0<=V and g0<=G
                           and (c in ('no_X','ordered')or u0-g0<=U-G)
                           and (c in ('no_B','ordered')or v0-u0+g0<=V-U+G)]
                    if not prior:continue
                    lo=min(t[0]for t in prior);hi=max(t[1]for t in prior)
                new[(U,V,G)]=(lo+price,hi+price)
            if not new:raise ValueError((g,model,t,c))
            scores[c]=new
    return {c:z[n,n,m]for c,z in scores.items()}

def main():
    data=[]
    for e,h,px in itertools.product('12',[365,700],[1,3,5,10]):
        for label in ['linked','stack','loose']:
            a,b=[forward(e+g,px,h,label)for g in 'HC']
            for m in a:
                lo=F(a[m][0],N[e+'H'])-F(b[m][1],N[e+'C'])
                hi=F(a[m][1],N[e+'H'])-F(b[m][0],N[e+'C'])
                data.append(dict(series=e,px=px,h=h,model=label,restriction=m,
                                 post_lo=lo,post_hi=hi,lo=float(lo),hi=float(hi)))
            if label in ('loose','linked'):
                g,=[v for v in read(ROOT/'results/bounds.csv')if (v['series'],v['h'],v['px'],v['model'])==(e,str(h),str(px),label)]
                assert F(g['post_min'])==lo and F(g['post_max'])==hi
            if label in ('stack','linked'):
                assert a['ordered'][1]>=a['joint'][1] and b['ordered'][0]<=b['joint'][0]
    write(ROOT/'results/linkage.csv',data)
    print('PASS daily enumerations',len(data),'pairs and 64 comparisons to graph endpoints')

if __name__=='__main__':main()
