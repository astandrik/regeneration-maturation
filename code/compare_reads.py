"""Keep calibration choices separate. Recompute the independent reader by the graph route."""
from fractions import Fraction as F
from itertools import product
from stages import ROOT,N,M,Empty,read,write,intervals,clocks,middle,gain
from symbols import alt_bands
from analysis import summarize
from ledgers import analyze
from expanded import hull
from two import corners,summaries,tighten
import json

def settings(g,info,med):
    entries=[]
    for bands in (middle(info,g) if med else [info]):
        try:
            entries.append(clocks(g,bands))
        except Empty:
            pass
    return entries

def compare():
    results=[]
    clocks_out=[]
    for reader,fn in [('reference',intervals),('independent',alt_bands),('widened',lambda g:hull(g,3))]:
        for fam in '12':
            h,c=(fn(fam+t) for t in 'HC')
            A,B,Z=(F(sum(tighten(z)[j]),len(z))for z,j in [(h['U'],0),(h['T'],1),(c['T'],1)])
            assert B>=A>Z
            weak=summaries(corners(h,0,0),corners(c,0,0),0)
            def graph(which,med):
                paths=[settings(fam+arm,{k:box[k] for k in which},med)
                       for arm,box in zip('HC',[h,c])]
                return summarize(*paths,dict(series=fam))
            stack=graph('TUR',False)
            full=graph('TUMR',True)
            simple=(A-Z)/(B-Z)
            levels=[simple,weak['share'],stack['ratio_min'],full['ratio_min']]
            assert all(x<=y for x,y in zip(levels,levels[1:]))
            results.append(dict(reader=reader,family=fam,A=A,B=B,C=Z,basic=simple,two=levels[1],
                                stack=levels[2],full=levels[3],Plo=full['post_min'],Phi=full['post_max'],
                                Tmin=full['total_min'],unified_stop_min=c['R'][-1][0]-h['R'][0][1]))
            if fam=='2':
                t=analyze('reading',{'2C':c,'2H':h},{})
                radius=min(-t['free_core_L'],t['free_core_U'],t['min_WM'],t['min_WD'])/2
                clocks_out.append(dict(reader=reader,C=t['nC'],H=t['nH'],tables=t['pairs'],radius=radius))
    write(ROOT/'results/readings.csv',results)
    write(ROOT/'results/visit_reads.csv',clocks_out)
    print('PASS nested comparisons and calendar differences on three information sets')

def anomaly():
    cert={}
    rows=[]
    for name,get,px in [('reference',intervals,3),('independent',alt_bands,3),
                        ('reference',intervals,5),('reference',intervals,10)]:
        def bands(g):return get(g) if name=='independent' else get(g,px)
        w={z:bands('1'+z) for z in 'HC'}
        for lag in (0,4):
            arms={}
            for label,sign in [('H',1),('C',-1)]:
                options=[]
                for b in middle(w[label],'1'+label):
                    try:
                        a=clocks('1'+label,b,d=lag)
                    except Empty:
                        continue
                    j,t=a.support(-sign,sign,365,cert=(e:={}))
                    options.append(((t-j)*sign,e['history']))
                val,p=max(options)
                arms[label]=val*sign,p
            h,t=arms['H'];c,u=arms['C']
            k=f'{name}/{px}/{lag}'
            cert[k]={'H':t,'C':u}
            rows.append(dict(reader=name,px=px,delay=lag,exception=lag,H=h,C=c,upper=F(h,36)-F(c,38)))
            if px!=3 or lag!=4:
                continue
            # One C death can be entered L days late. Other dates have lag <=4.
            # For any such record, at least 21-L post days are forced in C.
            # A single observed trajectory attains this lower bound at every L.
            indices=[i for i,z in enumerate(u) if z[3]<365 and z[4]>z[3]]
            assert len(indices)==1 and h==5 and c==17
            i,=indices
            assert tuple(u[i][1:])==(307,328,307,324)
            cert[k]['index']=i
            for L in range(5,22):
                new=u.copy()
                new[i]=(*u[i][:4],328-L)
                minimum=sum(min(z[4],365)-min(z[3],365) for z in new)
                assert minimum==21-L
                rows.append(dict(reader=name,px=px,delay=4,exception=L,H=h,C=minimum,
                                 upper=F(h,36)-F(minimum,38)))
    write(ROOT/'results/anomaly.csv',rows)
    (ROOT/'certificates/anomaly.json').write_text(json.dumps(cert,separators=(',',':'))+'\n')
    print('PASS independent reading, sign, one-date leverage and joint failure test')

if __name__=='__main__':
    compare()
    anomaly()
