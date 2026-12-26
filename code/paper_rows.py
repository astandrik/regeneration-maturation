"""Final rows for the weak-information and auxiliary-plot calculations."""
from fractions import Fraction as F
from pathlib import Path
from tables import line,rows,pct,fixed
from stages import N,M,MED
from itertools import product
import sys

def build(dst):
    def emit(file,values):
        (dst/(file+'.tex')).write_text('\n'.join(values)+'\n')
    v=rows('certificates/extra_visits')
    s=[]
    for code in ('2C','2H'):
        q=[r for r in v if r['arm']==code]
        assert [int(a['rank']) for a in q]==list(range(1,17))
        s.append([(int(z['b']),int(z['d'])) for z in q])
    both=[(*a,*b) for a,b in zip(*s,strict=True)]
    emit('checkedpairs',[line(i,*q) for i,q in enumerate(both,1)]+[r'\midrule',line('Sum',*[sum(y) for y in zip(*both)])])
    q=rows('results/two')
    entries=[]
    for scale,px,d,k in [('reference',3,0,0),('hull',3,0,0),('hull',3,4,0),('hull',3,4,1),
                         ('hull',3,4,2),('hull',5,4,1),('hull',10,4,1)]:
        sel=[a for a in q if (a['scale'],a['px'],a['lag'],a['k'])==(scale,str(px),str(d),str(k))]
        assert [a['series'] for a in sel]==['1','2']
        entries.append(line('Reference' if scale=='reference' else 'Widened',
                      px,d,k,*[pct(a['share']) for a in sel]))
    emit('tworows',entries)
    def age(v):
        return int(v) if F(v).denominator==1 else float(v)
    sample=[]
    for batch,name in [('1','HE-02'),('2','HE-04')]:
        for arm in 'CH':
            g=batch+arm
            sample.append(line(name if arm=='C' else '',arm,N[g],M[g],N[g]-M[g],*[age(v) for v in MED[g]]))
    emit('sample',sample)
    res=rows('results/expanded')
    def frac(v):
        return '$'+v+'$'
    printrows=[]
    for mode,label in [('primary3','Reference, 3 px'),('hull3','Widened, 3 px'),
                       ('primary4','Reference, 4 px'),('primary5','Reference, 5 px')]:
        z,=[r for r in res if r['mode']==mode]
        printrows.append(line(label,*[frac(z[k])for k in ('left_tail','right_tail','width_M','width_D','center_slack')]))
    emit('radiusrows',printrows)
    a=[]
    for z in rows('results/balance'):
        label='Reference' if z['bands']=='reference' else 'Widened'
        a.append(line(label,'Death' if z['held']=='D' else 'Maturation',
                      *['$'+str(int(F(z[k])*16))+'/16$'for k in ('left','right')]))
    emit('balancerows',a)
    land=rows('inputs/extra')
    e=[]
    for z in land:
        e.append(line('Death' if z['kind']=='T' else 'Maturation',z['g'][-1],
                     'First' if z['rank']=='1' else 'Last',
                     '$('+z['x']+','+z['y']+')$',fixed(z['y2'])))
    emit('landrows',e)
    order=[]
    for code in ('half','one','two'):
        a,b=[r for r in res if r['mode'] in ('primary3','hull3')]
        n=int(a['min_queries_'+code])
        assert all(int(r[x+'_queries_'+code])==n for r in (a,b) for x in ('min','max'))
        d={'half':0.5,'one':1,'two':2}[code]
        order.append(line(d,int(32*d),64-n,n))
    emit('queryrows',order)
    print('PASS seven publication row files')

if __name__=='__main__':
    build(Path(sys.argv[1]))
