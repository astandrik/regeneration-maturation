"""Direct paper tables for the nested inputs and a conditional diagnostic."""
from fractions import Fraction as F
from pathlib import Path
from itertools import product
from tables import fixed,pct,rows,line,base
from stages import read,ROOT,write,arm,variants,ratio,gain,END
from analysis import summarize

def primary():
    records=[]
    for e in '12':
        pairs=[list(variants(e+g,medians=True))for g in 'HC']
        for h in [365,700]:
            data=summarize(*pairs,dict(series=e,mode='medians'),h)
            records.append(data)
    write(ROOT/'results/with_medians.csv',records)

def new_tables(dst):
    dst=Path(dst)
    def emit(f,seq):(dst/(f+'.tex')).write_text('\n'.join(seq)+'\n')
    def interval(lo,hi):
        sign=lambda v:'+' if F(v)>0 else ''
        return '$'+sign(lo)+fixed(lo)+'$ to $'+sign(hi)+fixed(hi)+'$'
    v=rows('results/with_medians')
    b=rows('results/bounds')
    rest=rows('results/restricted')
    tag=['HE-02','HE-04']
    order=[('loose','Death and juvenile exit, order only'),
           ('joint_count','Early count and common early dates'),
           ('stack','Also the cumulative mature band'),
           ('linked','Also the maturation panel')]
    info=[]
    for mode,label in order:
        data=[q for q in b if (q['model'],q['px'],q['h'])==(mode,'3','700')]
        assert [q['series']for q in data]==['1','2']
        info.append(line(label,*[pct(q['ratio_min']) for q in data]))
    for gap,label in [('0','Also the four medians in each cross'),('1','Also at least one day for each maturer')]:
        data=[q for q in rest if (q['file'],q['axis'],q['px'],q['minimum_gap'])==('reference','base','3',gap)]
        assert len(data)==2
        info.append(line(label,*[pct(q['ratio_min']) for q in data]))
    emit('nestrows',info)
    data=[q for q in v if q['h']=='700']
    marks=[]
    for k,label in [('total','Total days'),('juvenile','Days before maturation'),('post','Days after maturation')]:
        marks.append(line(label,*[interval(q[k+'_min'],q[k+'_max'])for q in data]))
    marks.append(line('Share before maturation',*[pct(q['ratio_min'])+' to '+pct(q['ratio_max'])for q in data]))
    emit('medrows',marks)
    m=rows('results/lock')
    opts=[('reference','3','0','0','Primary bands only'),('reference','3','1','0','Also medians'),
          ('reference','3','1','1','Medians and a one-day gap'),('second','3','1','0','Second reading and medians'),
          ('reference','10','0','0','Ten pixels, bands only')]
    vals=[]
    for reader,px,use,gap,label in opts:
        x=[r for r in m if(r['reader'],r['px'],r['medians'],r['gap'],r['h'])==(reader,px,use,gap,'365')]
        assert [r['shared']for r in x]==['1','0']
        vals.append(line(label,*['$'+('+'if F(q['residual_hi'])>0 else '')+fixed(q['residual_hi'],3)+'$'for q in x[::-1]]))
    emit('lockrows',vals)
    v=rows('results/threshold_check')
    emit('caprows',[line(px,*[x['intercept']for x in v if int(x['px'])==px])for px in [3,7,8,9,10]])
    hidden=rows('results/hidden')
    emit('hiddenrows',[line(x['k'],'$'+fixed(x['margin4'])+'$','$'+fixed(x['margin_unbounded'])+'$',
        x['first_cap'])for x in hidden if x['k']in ('0','7','8','9','15','20')])
    v=rows('results/clock_limits')
    emit('limitrows',[line(name,tag_arm,*[x[key]for key in ['lists','max_low','min_high','min_M','min_D']])
           for mode,lab in [('primary3','Reference'),('hull3','Widened')] for tag_arm in 'CH'
           for name in [lab] for x in v if x['mode']==mode and x['arm']=='2'+tag_arm])
if __name__=='__main__':
    import sys
    primary()
    new_tables(sys.argv[1])

