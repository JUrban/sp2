"""Enumerate the modified D5 count proof. Gains in millionths."""
from itertools import combinations_with_replacement
from math import comb
from common5 import radial, graph, marks


def combine(unmarked, pair, ordinary, restricted, free, first, wide, both):
    def fallback(n):
        return 0 if n < 43 else graph.base(n)+free[n]

    results = [(6400,'no marks n<=43'),
               (unmarked[44]+graph.base(44)+first[44],'no marks n=44'),
               (unmarked[45]+graph.base(45)+both,'no marks n=45'),
               (unmarked[46]+fallback(46),'no marks n>=46')]

    def value(I, n):
        p = len(I)
        row = 0 if p == 4 or p == 3 and n >= 44 else 43 if n <= 43 else min(n,46-p)

        def tangent(i):
            trials = [ordinary[i,row,p]] + restricted.get((I,i,row),[])
            return max(v+(n-row)*r for v,r,t in trials)

        g = sum(map(tangent,I))/p - radial.pm*comb(p,2)
        if n == 43 and I == (0,0):
            return max(g+fallback(n),pair[0]-radial.pm+graph.base(43)+wide-110)
        if n == 44 and p == 1 and I[0] < 2:
            return g+graph.base(44)+wide
        if n in (44,45) and min(I) >= 4 and p < 4:
            return g+graph.base(n)+first[n]
        return g+fallback(n)

    for p in (1,2,3,4):
        for n in ((0,) if p == 4 else range(42,47)):
            val, I = min((value(I,n),I) for I in combinations_with_replacement(range(len(marks)),p))
            results.append((val,f'{p} marks n={n} rows {I}'))
    for val, label in results:
        print(label,float(val),flush=True)
    return min(v for v,l in results)
