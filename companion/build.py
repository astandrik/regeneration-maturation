"""Render a self-contained Russian guide from the model outputs."""
import csv
import json
from decimal import Decimal,ROUND_HALF_UP
from fractions import Fraction as F
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[1]
def rows(k):
    with (ROOT/'results'/(k+'.csv')).open() as f:
        return list(csv.DictReader(f))
def val(x):
    v=F(x)
    return str((Decimal(v.numerator)/Decimal(v.denominator)).quantize(Decimal('0.01'),
                    rounding=ROUND_HALF_UP)).replace('.' ,',').replace('-','−')
def record(r):
    low,high=map(F,(r['post_min'],r['post_max']))
    return dict(day=int(r['h']),total=[val(r['total_'+q]) for q in ('min','max')],
                pre=[val(r['juvenile_'+q]) for q in ('min','max')],
                post=[val(r['post_'+q]) for q in ('min','max')],lo=float(low),hi=float(high))
def dataset():
    base=rows('horizons')
    med=rows('with_medians')
    out=[]
    for z in '12':
        main=next(v for v in med if v['series']==z and v['h']=='700')
        loose=next(v for v in rows('bounds') if (v['series'],v['h'],v['px'],v['model'])==(z,'700','3','stack'))
        allpts=[record(q) for q in base if q['series']==z]
        assert [r['day'] for r in allpts]==list(range(181,701))
        key={q['h']:record(q) for q in med if q['series']==z}
        out.append(dict(family='HE-02' if z=='1' else 'HE-04',n=74 if z=='1' else 32,
                    lower=val(F(main['ratio_min'])*100),stack=val(F(loose['ratio_min'])*100),
                    med=key,all=allpts))
    visits=[dict(n=int(r['pairs']),r=val(r['center_slack'])) for r in rows('expanded')
            if r['mode'] in ('primary3','hull3')]
    assert len(visits)==2
    cases=rows('tie_cost')
    stress={}
    for rule in ('reference','center'):
        for gap in ('0','1'):
            pts=[dict(lag=int(r['L']),hh=int(r['H']),lo=int(r['C']),upper=val(r['upper']),
                   fraction=r['upper'],positive=F(r['upper'])>0)
                 for r in cases if r['rule']==rule and r['gap']==gap]
            assert [r['lag'] for r in pts]==list(range(4,22))
            stress[rule+gap]=pts
    return dict(arms=out,visits=visits,stress=stress)
def main(dst):
    text=(ROOT/'companion/template.html').read_text()
    assert text.count('DATA_PLACEHOLDER')==1
    data=json.dumps(dataset(),separators=(',',':'),ensure_ascii=False)
    assert '<' not in data
    Path(dst).write_text(text.replace('DATA_PLACEHOLDER',data))
    print('PASS standalone local guide')
if __name__=='__main__':
    main(sys.argv[1])
