"""Alternative optical reading at the native raster size. Requires pypdf and numpy.

No original tabulated positions, classifications of individual vertical segments or
fitted ages enter this reader. Compare files only after the second read is finished.
"""
from pathlib import Path
import sys,hashlib
from pypdf import PdfReader
import numpy as np
from stages import N,M,ROOT,write,read

def runs(x):
    x=np.asarray(x)
    return [(int(a[0]),int(a[-1]))for a in np.split(x,np.where(np.diff(x)!=1)[0]+1) if len(a)]
def ticks(img,x1,x2,y,days):
    black=(img<120).all(axis=2)
    seg=runs(np.flatnonzero(black[y+2:y+7,x1:x2].sum(axis=0)>=3)+x1)
    centers=[(u+v)/2 for u,v in seg if v-u<=6]
    assert len(centers)==len(days),(centers,days)
    return centers

def panel_a(img,e,kind):
    i=e=='2';mt=kind=='M'
    left,right=(1120,1510) if mt else (116,518 if i else 496)
    base=([802,1308],[801,1306])[mt][i]
    ages=([200,300,400,500,600] if not i else
          [200,300,400] if mt else [300,400,500])
    x=np.array(ticks(img,left,right,base,ages))
    y=np.array(ages)
    # For the uneven 1H axis, the second reading uses adjacent tick marks.
    def calibrate(col):
        r=int(np.clip(np.searchsorted(x,col),1,len(x)-1))
        beta=(y[r]-y[r-1])/(x[r]-x[r-1])
        return float(y[r]+beta*(col-x[r])),float(beta)
    xax=(1115 if not i else 1118)if mt else 112
    t=990 if i else 490
    yt=runs(t+np.flatnonzero((img[t:base-5,xax-7:xax-1,:]<130).all(2).sum(1)>3))
    assert len(yt)==5
    origin=sum(yt[0])/2;span=sum(yt[-1])/2-origin
    r,g,b=img.transpose(2,0,1)
    color={'C':(r-b>130)&(g-b>71)&(r-g<113),'H':(b-r>125)&(g-r>60)&(b-g<110)}
    for arm,mask in color.items():
        n=(M if mt else N)[e+arm]
        # Every first event is left unlocated, including those visible as the start
        # of a plateau. Use all ranks whose vertical step can be independently read.
        yield dict(series=e+arm,kind=kind,rank=1,n=n,px='',day='',days_per_px='',reading='covered')
        candidates=[]
        for k in range(2,n+1):
            v=round(origin+(k-.5)*span/n)
            spans=runs(left+np.flatnonzero(mask[v-1:v+2,left:right].sum(axis=0)>=2))
            if not spans: raise ValueError((e,arm,kind,k,'no stroke'))
            candidates.append([((a+b)/2,min(5,b-a+1),a,b)for a,b in spans])
        # Select a path maximizing the total clipped stroke width subject to
        # nondecreasing event order up to two pixels of line jitter. No manual
        # cut-outs of dashed medians, numbers, ticks or overlapping sections.
        prev=[(0,-1,())]
        for k,options in enumerate(candidates,2):
            fresh=[]
            for col,width,l,r in options:
                p=[z for z in prev if z[1]<=col+2]
                if p:
                    val,prior,chosen=max(p)
                    fresh.append((val+width,col,chosen+((col,width),)))
            if not fresh:raise ValueError((kind,e,arm,k,options))
            prev=fresh
        opt=max(prev)[-1]
        for k,(col,width) in enumerate(opt,2):
            day,dx=calibrate(col)
            yield dict(series=e+arm,kind=kind,rank=k,n=n,px=col,day=round(day,7),
                       days_per_px=round(dx,11),reading='middle' if width>=3 else 'thin')

def panel_b(img):
    # Estimate fractions by horizontal change points in each S1 panel.
    # Orange hues have almost all their separation in the blue channel.
    # Blue hues are separated mostly in the red channel.
    for g,left,right,top,bottom,ax1,ax2,base,days in [
           ('1C',811,1354,119,456,798,1364,456,range(150,451,50)),
           ('1H',1502,2046,119,456,1506,2047,456,range(200,601,100)),
           ('2C',811,1354,628,965,798,1364,965,range(150,401,50)),
           ('2H',1502,2046,628,965,1506,2047,965,range(200,401,100))]:
        x=ticks(img,ax1,ax2,base,days)
        dayperpx=(days[-1]-days[0])/(x[-1]-x[0])
        region=img[top:bottom,left:right+1,:]
        # The rank indicator switches at most once along a horizontal line.
        # Estimate the change by a bounded continuous color contrast, once
        # per offset. Use the central change over the middle half of each band.
        colors=([[246,222,178],[233,159,2],[241,197,108]] if g[-1]=='C'
                else [[183,211,232],[1,114,180],[114,170,207]])
        dis=np.array([((region.astype(np.int32)-np.array(color))**2).sum(2)
                      for color in colors])
        for kind,size in [('U',N[g]),('R',M[g])]:
            outer=0 if kind=='U'else 1
            d=dis[outer];o=np.minimum(dis[2],dis[1-outer])
            delta=(o-d)/(o+d+1) if kind=='U' else (d-o)/(o+d+1)
            for rank in range(1,size+1):
                cut=[round((bottom-top)*(rank-1+q/4)/N[g])for q in (1,3)]
                row=delta[cut[0]:cut[1]+1]
                score=np.concatenate([np.zeros((len(row),1)),row.cumsum(axis=1)],axis=1)
                candidates=score.argmax(axis=1)
                ix=float(np.median(candidates))
                if ix>=len(delta[0])-3:ix=float(len(delta[0]))

                col=left+ix-.5
                day=days[0]+dayperpx*(col-x[0])
                yield dict(series=g,kind=kind,rank=rank,n=size,px=col,day=round(day,7),
                           days_per_px=round(dayperpx,11),reading='edge' if ix>=len(delta[0])-3 else 'stack')

def obtain(file):
    assert hashlib.sha256(file.read_bytes()).hexdigest()=='bbb5ddb9ec0b7a94189e9059e9935e230ca1821199cf4a0d64ea5d98c66af0b1'
    pdf=PdfReader(file)
    im=lambda k:np.asarray(pdf.pages[k-1].images[0].image.convert('RGB'),dtype=np.int16)
    a=im(50)
    rows=[]
    for e in '12':
        for j in 'TM':rows.extend(panel_a(a,e,j))
    rows.extend(panel_b(im(57)))
    assert len(rows)==366
    return rows
def compare(rows):
    lookup={(r['series'],r['kind'],int(r['rank'])):r for r in read(ROOT/'inputs/reference.csv')}
    for q in 'TMUR':
        delta=[]
        for r in rows:
            if r['kind']!=q or r['px']=='':continue
            k=(r['series'],r['kind'],r['rank'])
            z=lookup[k]
            diff=r['px']-float(z['px'])
            delta.append((abs(diff),k,round(r['day']-float(z['day']),3)))
        print(q,len(delta),'matched',sum(d[0]<=2 for d in delta),'within 2 px. Max, key, age drift',max(delta))
if __name__=='__main__':
    rows=obtain(Path(sys.argv[1]))
    write(Path(sys.argv[2]),rows)
    compare(rows)

