"""Cross-check HE-04 extreme markers in two sex plots, conditional on visibility.

Seeds are visual readings in native zero-based pixels. The alternative
uses a local darkness centroid around each seed. It is not blind to the
initial positions. No inference about identity or the multiplicity of
overlapping symbols is made.
"""
from pathlib import Path
from hashlib import sha256
from fractions import Fraction as F
import sys
from pypdf import PdfReader
from stages import write

def centroid(img,x0,x1,y,half,floor):
    values=[]
    for row in range(y-half,y+half+1):
        gray=sum(sum(img.getpixel((x,row))) for x in range(x0,x1))
        values.append((row,max(0,3*(255-floor)*(x1-x0)-gray)))
    return F(round(100*F(sum(r*w for r,w in values),sum(w for r,w in values))),100)

def retrieve(p):
    assert sha256(p.read_bytes()).hexdigest()=='bbb5ddb9ec0b7a94189e9059e9935e230ca1821199cf4a0d64ea5d98c66af0b1'
    f=PdfReader(p)
    out=[]
    for code,n,marks,ticks,col in [
        ('T',50,[(856,1225),(689,1133),(925,1226),(742,1105)],(1237,1146,1055),(605,608)),
        ('M',57,[(477,879),(228,778),(557,879),(302,750)],(F('888.5'),F('791.5'),694),(111,116))]:
        a=f.pages[n-1].images[0].image.convert('RGB')
        tick=[centroid(a,*col,round(q),4,35) for q in ticks]
        assert abs(tick[0]+tick[2]-2*tick[1])<1
        for i,(x,y) in enumerate(marks):
            g='2C' if i<2 else '2H'
            rank=1 if i%2==0 else 16
            alt=centroid(a,x-3,x+4,y,5,70 if i<2 else 75)
            assert abs(alt-y)<2
            out.append(dict(g=g,kind=code,rank=rank,x=x,y=y,t200=ticks[0],t400=ticks[1],t600=ticks[2],
                            y2=alt,c200=tick[0],c400=tick[1],c600=tick[2]))
    return out

if __name__=='__main__':
    write(sys.argv[2],retrieve(Path(sys.argv[1])))
