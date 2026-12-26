"""Check the role of dropping either or both maturation lists."""
from stages import arm,write,ROOT,ENTRY,END
from analysis import endpoint
from fractions import Fraction as F

def main():
    rows=[]
    for model,stop in [('joint_count',218),('stack',453),('linked',453)]:
        h,c=[arm('1'+g,model=model) for g in 'HC']
        q={day:endpoint(h,c,-1,1,day,1) for day in range(ENTRY,END+1)}
        assert [k for k,v in q.items() if v<0]==list(range(213,stop+1))
        assert q[365]==F(1787 if stop==218 else -449,684)
        rows.extend(dict(model=model,h=k,upper=v) for k,v in q.items())
        print('PASS',model,213,stop,q[365])
    write(ROOT/'results/negative_days.csv',rows)

if __name__=='__main__':
    main()
