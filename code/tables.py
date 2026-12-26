"""Generate data rows for the LaTeX tables from numerical files."""
from fractions import Fraction as F
from decimal import Decimal,ROUND_HALF_UP,getcontext
from pathlib import Path
import csv,sys
base=Path(__file__).resolve().parents[1]
def rows(n):
    with (base/(n+'.csv')).open()as f:return list(csv.DictReader(f))
def line(*x):return ' & '.join(map(str,x))+r'\\'
def fixed(v,k=2):
    x=F(v)
    return str((Decimal(x.numerator)/Decimal(x.denominator)).quantize(Decimal(1).scaleb(-k),rounding=ROUND_HALF_UP))
def pct(v):return fixed(100*F(v))+r'\%'
def build(dst):
    dest=Path(dst)
    def emit(f,r): (dest/(f+'.tex')).write_text('\n'.join(r)+'\n')
    visits=rows('certificates/visits')
    g=lambda z:[(int(x['recorded_M']),int(x['recorded_D']))for x in visits if x['group']==z]
    v=[(*x,*y)for x,y in zip(g('2C'),g('2H'),strict=True)]
    emit('pairs',[line(i,*q)for i,q in enumerate(v,1)]+[r'\midrule',line('Sum',*[sum(x)for x in zip(*v)])])
    drop=rows('results/missing')
    data=[]
    for d in [0,4]:
        for k in range(3):
            r=[a for a in drop if (a['delay'],a['k'],a['scenario'])==(str(d),str(k),'all')]
            assert [u['series']for u in r]==['1','2']
            data.append(line(d,k,*[fixed(a['min_total'])for a in r],*[pct(a['share'])for a in r]))
        if not d:data.append(r'\midrule')
    emit('lossrows',data)
    scores=rows('results/medians')
    tab=[]
    def formatp(p):
        if p<.0001:
            a,b=f'{float(p):.2e}'.split('e')
            return '$'+a+r'\times10^{'+str(int(b))+'}$'
        return fixed(p,6)
    for i,s in enumerate(['1','2']):
        for m in ['T','J']:
            l={q['case']:F(int(q['numer']),int(q['denom']))for q in scores if
               (q['series'],q['scenario'],q['metric'])==(s,'med_strict',m)}
            tab.append(line('HE-02' if s=='1' else 'HE-04','$'+m+'$',
                formatp(l['none']),formatp(max(l['extra_H'],l['extra_C'])),formatp(max(l[x]for x in ['both','none','extra_H','extra_C']))))
        if i==0:tab.append(r'\midrule')
    emit('tailrows',tab)
    op=rows('results/optical')
    tab=[]
    for label,file,axis,px in [('Primary, 3 pixels','reference','base',3),
             ('Second reading, 3 pixels','second','base',3),
             ('Outside ticks, 3 pixels','reference','outer',3),
             ('Piecewise, 3 pixels','reference','piecewise',3),
             ('Primary, 10 pixels','reference','base',10)]:
        r={x['series']:pct(x['ratio_min'])for x in op if
           (x['reader'],x['axis'],x['px'])==(file,axis,str(px))}
        tab.append(line(label,r.get('1','---'),r['2']))
    emit('readingrows',tab)
if __name__=='__main__':build(sys.argv[1])

