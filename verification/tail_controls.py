"""Falsification cases for ties and the calendar in the HE-04 diagnostic."""
from itertools import product, combinations
from math import comb
from second_test import choices, pvalue, pooled
from visit_enum import menus, lists, strict_match, MED, GRID

def visit_vectors(g):
    choices = menus(g)
    a, b = MED[g]
    mat = list(lists(choices['M'], a))
    return [d for d in lists(choices['D'], b) if any(strict_match(m,d) for m in mat)]

def frontier(values, direction):
    return [a for a in values if not any(
        b != a and all(direction*x <= direction*y for x,y in zip(b,a,strict=True))
        for b in values)]

def strict_count(h,c,x,y):
    by_size = pooled(h,c)
    total = 0
    for k in range(3):
        origin, row = by_size[17-k]
        for extra in combinations([x,y], k):
            i = sum(h) + x + 1 - sum(extra) - origin
            total += row[min(max(0,i),len(row)-1)]
    return total

def main():
    denominator=comb(34,17)
    for visit in [False,True]:
        def vectors(g):
            return visit_vectors(g) if visit else choices(g,'T').keys()
        h=frontier(vectors('2H'),1)
        c=frontier(vectors('2C'),-1)
        def upper(x,y):
            n=max(pvalue(a,b,x,y) for a,b in product(h,c))*denominator
            assert n.denominator==1
            return n.numerator
        if visit:
            assert 184 in GRID and 657 in GRID and 659 not in GRID
            assert upper(182,659)==96818070
            assert upper(184,657)==94830870
        else:
            assert (len(h),len(c))==(6,4)
            n=max(strict_count(a,b,182,659) for a,b in product(h,c))
            assert n==115864745 and n*20<denominator
            assert upper(181,658)==116537651
            assert upper(182,658)==115920079
            assert upper(182,659)==116718273
        print('PASS visits',visit, 'frontier',len(h),len(c), '182 659',upper(182,659))
if __name__=='__main__':
    main()
