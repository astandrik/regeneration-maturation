"""Pointwise descriptive envelopes. Different dates may use different histories."""
from stages import arm,write,ROOT,ENTRY,END
from analysis import endpoint,PRICES
from itertools import groupby

def main():
    grid=[];spans=[]
    for e in '12':
        a,b=[arm(e+g)for g in 'HC']
        data=[]
        for h in range(ENTRY,END+1):
            r=dict(series=e,h=h)
            for what,(j,t)in PRICES.items():
                for sign,suffix in [(-1,'min'),(1,'max')]:
                    r[what+'_'+suffix]=endpoint(a,b,j,t,h,sign)
            data.append(r)
        grid.extend(data)
        for what in PRICES:
            def status(r):
                return 'negative' if r[what+'_max']<0 else 'positive' if r[what+'_min']>0 else 'unresolved'
            for code,block in groupby(data,status):
                rows=list(block)
                spans.append(dict(series=e,component=what,sign=code,first=rows[0]['h'],last=rows[-1]['h']))
    write(ROOT/'results/horizons.csv',grid)
    write(ROOT/'results/spans.csv',spans)
    print('PASS pointwise ranges',len(grid)*6,'endpoints,',len(spans),'constant-sign blocks')

if __name__=='__main__':main()
