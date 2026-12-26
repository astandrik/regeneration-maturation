"""Encode the independent reader's publication-scale windows.

The manual choices for Fig. 1 were made from the original PDF before this
reader saw any other coordinate file. To avoid storing a second copy of
the points, encode the differences from the reference x positions below
in units of half a pixel. S1 boundaries are re-extracted independently.
"""
from fractions import Fraction as F
from pathlib import Path
from math import floor,ceil
from statistics import median
from hashlib import sha256
from stages import ROOT,read,write,N,M
from pypdf import PdfReader
import sys

OFFSETS={
    '1CT': {2: -1, 14: 1, 15: 1, 16: 1, 21: 3, 22: 2, 23: 1, 32: 3, 36: 1, 37: 1, 38: 1},
    '1HT': {1: -1, 6: -1, 9: -1, 10: -1, 11: -1, 15: 1, 16: 1, 17: -2, 19: -1, 21: -1, 25: -1, 26: 1, 34: -1, 36: -2},
    '2CT': {10: 4},
    '2HT': {2: 1, 3: -1, 7: 2, 8: -1},
    '1CM': {1: -1, 6: 1, 25: 1},
    '1HM': {4: 1, 5: 1, 6: 1, 7: 1, 8: 2, 9: 1, 10: 1, 11: 1, 12: 2, 13: -1, 14: 1},
    '2CM': {10: 4, 11: 4, 12: 1},
    '2HM': {2: -2, 8: -1, 9: -1, 10: -1, 11: 1, 14: 1, 15: 1, 16: 2},
}
AXES={'1T':(F('133.5'),447,200,600),'2T':(F('233.5'),F('368.5'),300,400),
      '1M':(1147,1453,200,600),'2M':(F('1133.5'),F('1386.5'),200,400)}
STACK={'1C':(807,1354,150,450),'1H':(1553,1993,200,600),
       '2C':(807,1299,150,400),'2H':(F('1578.5'),1902,200,400)}

def cells(pdf):
    assert sha256(pdf.read_bytes()).hexdigest()=='a521f68302da9dab58cc65386d412bf4cb1ab745913f1e5ebff31950fc9933a3'
    im=PdfReader(pdf).pages[0].images[0].image.convert('RGB')
    assert im.size==(2048,1479)
    for r in read(ROOT/'inputs/reference.csv'):
        g,k=r['series'],r['kind']
        rank=int(r['rank'])
        if k in 'TM':
            x=F(r['px'])+F(OFFSETS[g+k].get(rank,0),2) if r['px'] else None
            extra=(rank==1)
            axis=AXES[g[0]+k]
            edge=False
        else:
            h=g[1]=='H'
            left,right=(1501,2047) if h else (811,1355)
            channel=0 if h else 2
            level={'U':148,'R':57}[k] if h else {'U':142,'R':53}[k]
            center=(119 if g[0]=='1' else 628)+round((rank-0.5)*337/N[g])
            def start(j):
                return next((i for i in range(left,right) if im.getpixel((i,j))[channel]<level),right)
            x=F(median(start(center+i) for i in (-1,0,1)))-F(1,2)
            edge=g=='1C' and k=='U' and rank==N[g]
            extra=edge
            axis=STACK[g]
        l,r=181,700
        if x is not None:
            a,b,c,d=axis
            scale=F(d-c)/(b-a)
            y=c+(x-a)*scale
            width=1+scale*(3+2*int(extra))
            l=ceil(y-width)
            if not edge:
                r=floor(y+width)
        yield dict(group=g,kind=k,rank=rank,x=x if x is not None else '',low=max(181,l),high=min(700,r))
if __name__=='__main__':
    write(sys.argv[2],list(cells(Path(sys.argv[1]))))
