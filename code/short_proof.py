"""A six-rank sign check and a forced long recorded interval, HE-02."""
from fractions import Fraction as F
import json
from stages import ROOT,write,read,clocks,Empty,intervals,middle
from expanded import hull

def first_fit(g,w,med,lag,limit):
    for box in (middle(w,g) if med else [w]):
        try:
            problem=clocks(g,box,d=lag,cap=limit)
        except Empty:
            continue
        story=problem.decode(problem.net.L)
        assert max(x[4]-x[3] for x in story)<=limit
        return story
    return None

def certificate(c,h):
    # Only the death and status plots, not the separate maturation curve.
    dm=c['T'][27][0]
    e=c['U'][27][1]
    a=c['R'][20][1]
    b=c['R'][21][0]
    lo,hi=h['R'][0][0],h['R'][1][0]
    return dict(C_M21_hi=a,C_U28_hi=e,C_M22_lo=b,C_D28_lo=dm,H_M1_lo=lo,H_M2_lo=hi)

def main():
    results=[]
    witnesses={}
    cases={'reference':intervals,'hull':hull}
    for name,fn in cases.items():
        for px in (3,5,10):
            c,h=(fn(g,px) for g in ('1C','1H'))
            q=certificate(c,h)
            end,start=q['C_D28_lo'],q['C_M21_hi']
            cut=q['C_U28_hi']
            good=cut<min(q['C_M22_lo'],end)
            for lag in (0,4):
                direct=max(0,min(end-lag,365)-start) if good else 0
                high=max(0,365+lag-q['H_M1_lo'])
                assert q['H_M2_lo']>=365+lag
                price=F(high,36)-F(direct,38)
                # Saturate the short certificate, or find the actual
                # minimum using full panels and medians by bisection.
                l,r=-1,80
                witness=first_fit('1C',c,True,lag,r)
                assert witness
                while r-l>1:
                    m=(l+r)//2
                    v=first_fit('1C',c,True,lag,m)
                    if v is None:
                        l=m
                    else:
                        witness=v
                        r=m
                assert r>=direct
                assert r==max(i[4]-i[3] for i in witness)
                if px==3:
                    assert r==direct==21-lag
                results.append(dict(bands=name,px=px,delay=lag,**q,H_upper=high,
                                    C_lower=direct,direct_bound=price,least_longest=r))
                witnesses[f'{name}/{px}/{lag}']=witness
    write(ROOT/'results/short_proof.csv',results)
    (ROOT/'certificates/short_proof.json').write_text(json.dumps(witnesses,separators=(',',':'))+'\n')
    print('PASS six-rank proof, three tolerances, two scales and two delays')

if __name__=='__main__':
    main()
