"""Sensitivity to eight additional plotted extrema, conditional on their reading."""
from math import ceil,floor
from fractions import Fraction as F
from stages import intervals,ROOT,read,write,MED
from expanded import hull
from ledgers import analyze
from reversal import SCHEMES

def reconstruct(row,how):
    a,b,y=[F(row[k]) for k in (('t200','t600','y') if how=='visual' else ('c200','c600','y2'))]
    scale=400/(a-b)
    return 200+scale*(a-y),scale

def dates(g,r,mode,source):
    kind=['ref','outside','piece','other','hull'].index(mode)
    if kind==4:
        b=hull(g,3)
    else:
        name,ax=SCHEMES[kind]
        b=intervals(g,3,file=name,axis=ax)
    for row in read(ROOT/'inputs/extra.csv'):
        if row['g']!=g:
            continue
        avg,s=reconstruct(row,source)
        k=row['kind']
        i=int(row['rank'])-1
        a,c=b[k][i]
        b[k][i]=(max(a,ceil(avg-1-r*s)),min(c,floor(avg+1+r*s)))
    return b

def possible(g,b):
    # No early deaths, no lower gap. Earliest ranks in any feasible
    # middle-rank pair suffice to check non-strict ordered events.
    from stages import middle
    for w in middle(b,g):
        u=t=181
        for i in range(16):
            u=max(u,*(w[k][i][0] for k in 'UMR'))
            t=max(t,u,w['T'][i][0])
            if any(u>w[k][i][1] for k in 'UMR') or t>w['T'][i][1]:
                break
        else:
            return True
    return False

def example(g,b):
    for row in read(ROOT/'certificates/visits.csv'):
        if row['group']!=g:
            continue
        i=int(row['rank'])-1
        for k in b:
            value=int(row['recorded_D' if k=='T' else 'recorded_M'])
            l,r=b[k][i]
            if not l<=value<=r:
                return False
    return True

def main():
    out=[]
    for which in ('visual','center'):
        for r in (F(1,2),1,F(3,2),2,3):
            for mode in ('ref','outside','piece','other','hull'):
                b={g:dates(g,r,mode,which) for g in ['2C','2H']}
                tied=all(possible(g,w) for g,w in b.items())
                eye=all(example(g,w) for g,w in b.items())
                result=analyze('aux',b,{})
                assert not result or tied
                radius=min(-result['free_core_L'],result['free_core_U'],result['min_WM'],result['min_WD'])/2 if result else ''
                out.append(dict(reader=which,px=r,mode=mode,integer_feasible=int(tied),example=int(eye),
                                pairs=result['pairs'] if result else 0,radius=radius))
    write(ROOT/'results/vertical.csv',out)
    print('PASS 8 additional marker windows and 50 calibration scenarios')

if __name__=='__main__':
    main()
