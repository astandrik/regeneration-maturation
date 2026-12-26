"""Read published step coordinates. Input is the original author PDF in PMC.
This is an aggregate rank calculation; neither rows nor ranks are animal IDs.
"""
import sys,csv,hashlib,math
from pathlib import Path
from collections import Counter
import numpy as np
from pypdf import PdfReader

PAPER="bbb5ddb9ec0b7a94189e9059e9935e230ca1821199cf4a0d64ea5d98c66af0b1"
# Crop, y100, y0, two calibrated abscissae in age days, n_control, n_other.
PANELS={
'D':(121,493,500.5,788.5,133.5,200,447.,600,38,36),
'F':(1121,1498,500.5,788.5,1147.,200,1453.,600,29,16),
'H':(121,494,1005.5,1293.,233.5,300,368.5,400,16,16),
'J':(1122,1506,1005.5,1293.,1133.5,200,1386.5,400,16,16)}
# First published levels begin at the first event, not 100%. In H and J the blue
# plateau covers the first orange plateau, so its position is unknown.
START={'DC':130,'DH':151.5,'FC':1144.5,'FH':1276,'HH':130,'JH':1158}
# Only ambiguous rows. Bounds of the actual vertical trace after visual verification.
# The other glyphs are median dashes or printed legend numerals.
BANDS={('DC',4):(132,145),('DC',6):(143,154),('DC',23):(209,218),
       ('DC',25):(215,225),('DC',32):(243,254),('DC',33):(264,277),('DC',38):(325,338),
       ('DH',12):(251,264),('DH',14):(260,274),('DH',22):(330,341),('DH',24):(330,342),
       ('DH',26):(342,352),('DH',27):(342,352),('DH',28):(342,352),('DH',30):(342,352),
       ('DH',32):(345,354),('DH',34):(381,393),('FC',3):(1145,1153),('FC',8):(1156,1164),
       ('FC',13):(1193,1203),('FC',21):(1222,1235),('FC',24):(1247,1257),('FC',25):(1249,1259),
       ('FC',29):(1304,1316),('FH',12):(1347,1359),('HC',2):(148,160),('HC',11):(211,221),
       ('HC',14):(246,260),('JC',2):(1174,1188),('JC',14):(1266,1278),
       ('HH',12):(453,466),('JH',2):(1189,1199),('JH',12):(1461,1474)}
# S1 count stacks. First color denotes a living juvenile, second ever
# matured, third the absorbing pre-maturity loss. No independent mature-life label.
PAL={'C':[[246,222,178],[233,159,2],[241,197,108]],
     'H':[[183,211,232],[1,114,180],[114,170,207]]}
STACK=[('1C',38,29,118.5,456.8,811,1354,807.1,150,1354.1,450),
       ('1H',36,16,118.5,456.8,1502,2046,1553,200,1993,600),
       ('2C',16,16,627.5,965.5,811,1354,807,150,1298.75,400),
       ('2H',16,16,627.5,965.5,1502,2046,1578.5,200,1902,400)]

def write(path,data):
    with path.open('x',newline='')as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]),lineterminator='\n')
        w.writeheader();w.writerows(data)
def pieces(index):
    return [z for z in np.split(index,np.where(np.diff(index)>1)[0]+1)if len(z)]
def observation(series,kind,rank,n,x,x0,t0,x1,t1,source):
    ppm=(t1-t0)/(x1-x0)
    return dict(series=series,kind=kind,rank=rank,n=n,px=x if x is not None else '',
             day=round(t0+(x-x0)*ppm,7)if x is not None else '',days_per_px=round(ppm,11),reading=source)
def main_lines(a):
    red,green,blue=np.moveaxis(a.astype(np.int16),-1,0)
    colors={'C':(red>164)&(green>90)&(blue<120)&(red-blue>124),
            'H':(red<95)&(blue>118)&(blue-red>105)}
    for k,(left,right,top,bottom,x0,t0,x1,t1,nc,nh)in PANELS.items():
        for g,n in [('C',nc),('H',nh)]:
            kind='T' if k in 'DH' else 'M'
            series=('1'if k in 'DF'else'2')+g
            mask=colors[g]
            for rank in range(1,n+1):
                if rank==1:
                    x=START.get(k+g)
                    source='first'if x is not None else 'covered'
                    if x is not None:
                        y=round(top+(bottom-top)/n)
                        assert mask[y-1:y+2,int(x)-1:int(x)+3].any()
                else:
                    y=round(top+(bottom-top)*(rank-.5)/n)
                    lo,hi=BANDS.get((k+g,rank),(left,right))
                    xs=np.flatnonzero(mask[y-1:y+2,lo:hi].sum(0)>=2)+lo
                    segments=[v for v in pieces(xs)if len(v)>1]
                    assert len(segments)==1,(k,g,rank,len(segments))
                    x=float(np.mean(segments[0]))
                    source='thin'if len(segments[0])<3 else 'middle'
                yield observation(series,kind,rank,n,x,x0,t0,x1,t1,source)

def stacks(b):
    for series,n,m,top,bottom,left,right,x0,t0,x1,t1 in STACK:
        palette=np.array(PAL[series[-1]],dtype=float)
        for kind,size in [('U',n),('R',m)]:
            for k in range(size):
                j=int(round(top+(bottom-top)*(k+.5)/n))
                strip=b[j-1:j+2,left:right+1].astype(float)
                colors=np.argmin(np.sum((strip[:,:,None,:]-palette)**2,axis=3),axis=2)
                state=(colors==1)if kind=='R'else(colors!=0)
                mask=state.sum(0)>=2
                # Use monotone fit to handle single-pixel noise. A last vertical segment
                # touching the right frame is flagged for a wider error interval.
                loss=np.r_[0,mask.cumsum()]+np.r_[(~mask)[::-1].cumsum()[::-1],0]
                k0=int(np.argmin(loss))
                assert loss[k0]<=2
                y=left+k0-.5
                yield observation(series,kind,k+1,size,y,x0,t0,x1,t1,'edge'if k0>=len(mask)-2 else 'stack')

def main(pdf,out):
    assert hashlib.sha256(pdf.read_bytes()).hexdigest()==PAPER
    f=PdfReader(pdf);assert len(f.pages)==64
    a,b=[np.asarray(f.pages[i-1].images[0].image.convert('RGB'))for i in (50,57)]
    assert a.shape==(1387,2048,3)and b.shape==(1479,2048,3)
    rows=list(main_lines(a))+list(stacks(b))
    assert Counter(x['kind']for x in rows)=={'T':106,'M':77,'U':106,'R':77}
    for series in ('1C','1H','2C','2H'):
        for kind in ('T','M','U','R'):
            y=[v['day']for v in rows if v['series']==series and v['kind']==kind and v['day']!='']
            assert min(np.diff(y))>=-2
    out.mkdir(exist_ok=True)
    write(out/'ranks.csv',rows)
    print('PASS',len(rows),'rank positions; first levels not traced',sum(r['day']==''for r in rows))
if __name__=='__main__':main(*map(Path,sys.argv[1:]))
