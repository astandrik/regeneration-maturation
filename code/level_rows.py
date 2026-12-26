"""Reader comparison, interval proof and chronology values used in the paper."""
from pathlib import Path
import sys
from tables import rows,pct,fixed,line
from fractions import Fraction as F

def make(dst):
    def save(stem,lines):
        (dst/(stem+'.tex')).write_text('\n'.join(lines)+'\n')
    ref=rows('results/readings')
    ordered=['reference','independent','widened']
    names=['Reference','New reading','Widened']
    use=[]
    for reader,name in zip(ordered,names):
        for n,cross in zip('12',['HE-02','HE-04']):
            r,=[x for x in ref if x['family']==n and x['reader']==reader]
            use.append(line(name if n=='1' else '',cross,*[pct(r[v]) for v in ('basic','two','stack','full')]))
    save('levels',use)
    v=rows('results/visit_reads')
    assert [z['reader'] for z in v]==ordered
    save('clocksizes',[line(name,z['C'],z['H'],f"{int(z['tables']):,}".replace(',',r'\,'),'$'+z['radius']+'$') for z,name in zip(v,names)])
    d=rows('results/short_proof')
    save('caps',[line(z['px'],z['delay'],z['H_upper'],z['least_longest'],
              '$'+z['direct_bound']+'$') for z in d if z['bands']=='reference'])
    dates=rows('results/anomaly')
    save('anomalyrows',[line(r['delay'],r['exception'],r['H'],r['C'],'$'+r['upper']+'$')for r in dates
         if r['reader']=='reference' and r['px']=='3' and r['exception'] in ('0','4','15','16')])
    from symbols import alt_bands
    from expanded import hull
    from stages import intervals
    a=[]
    for g,s,i,label,kind in [('1C','R',21,'S1B','M'),('1C','U',28,'S1B','J'),
        ('1C','R',22,'S1B','M'),('1C','T',28,'1D','D'),
        ('1H','R',1,'S1C','M'),('1H','R',2,'S1C','M')]:
        l,t=intervals(g)[s][i-1]
        assert (l,t)==hull(g,3)[s][i-1]==alt_bands(g)[s][i-1]
        a.append(line(g[-1],label,'$'+kind+'_{('+str(i)+')}$',str(l)+'--'+str(t)))
    save('sixrows',a)
    print('PASS five additional publication tables')
if __name__=='__main__':
    make(Path(sys.argv[1]))
