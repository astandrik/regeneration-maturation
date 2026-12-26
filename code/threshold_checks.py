"""Critical cap and missed-death sensitivity when the printed medians are enforced."""
from fractions import Fraction as F
from stages import ROOT,variants,read,write
from datetime import date
import json

def run():
    rows=[];proof={}
    known={int(r['px']):r for r in read(ROOT/'results/joint_front.csv') if r['series']=='2'}
    for px in range(3,11):
        for med,gap in [(False,0),(True,0),(True,1)]:
            modes={}
            for g,s in [('2H',-1),('2C',1)]:
                candidates=variants(g,px=px,d=4,gap=gap,recorded_gap=gap,medians=med)
                count=0;opt=None
                for a in candidates:
                    u,v=a.support(s*2,-s,cert=(z:={}))
                    count+=1
                    score=2*u-v
                    if opt is None or s*(score-opt[0])>0:
                        opt=(score,z['history'])
                assert opt is not None
                modes[g]=(opt[0],opt[1],count)
            h,c=modes['2H'],modes['2C']
            assert h[0]/16>181 and c[0]/16<700
            B=h[0]-c[0]+181-700
            # Adding records in both arms gives the most adverse score.
            # Include 0 additions and deaths limited to the posting age.
            pub=(date(2026,11,18)-date(2025,1,29)).days
            assert pub==658 and c[0]/16<pub
            atpost=min(F(h[0],16),F(h[0]+2*181-pub,17))-max(F(c[0],16),F(c[0]+pub,17))
            assert 17*atpost==B-477+42
            proof[f'{px}/{int(med)}/{gap}']={g:s[1] for g,s in modes.items()}
            rows.append(dict(px=px,medians=int(med),gap=gap,boxes_H=h[2],boxes_C=c[2],
                             H=h[0],C=c[0],intercept=B,cap_equal=B if 0<=B<=519 else 'outside',
                             cap_below=B+1 if B<519 else 'none',post_margin=atpost))
            if not med:assert F(B-519,17)==F(known[px]['half_margin'])
            print(px,int(med),gap,B,atpost,flush=True)
    write(ROOT/'results/threshold_check.csv',rows)
    (ROOT/'certificates/thresholds.json').write_text(json.dumps(proof,separators=(',',':'))+'\n')
    print('PASS median and minimum-gap versions of the half threshold')
if __name__=='__main__':run()

