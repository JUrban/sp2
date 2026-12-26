"""Rigorous comparison with the angular endpoint in weighted/certificates.csv."""
import csv
from decimal import Decimal
import subprocess
from verify import arb, ctx, jacobi, angular, HERE


def table(f):
    return {int(r['dimension']): r for r in csv.DictReader(f)}


if __name__ == '__main__':
    root = HERE.parents[1]
    with (root/'weighted'/'certificates.csv').open() as f:
        old = table(f)
    with (HERE/'certificates.csv').open() as f:
        new = table(f)
    assert list(new) == list(old) == list(range(97,4097))
    for n,r in new.items():
        w = old[n]
        k = int(w['degree'])
        ctx.prec = 160+2*k
        s = jacobi(n,k,0,arb(0),arb(w['left']),arb(w['right']))
        base = angular(n,k,0,arb(0))*((1-s)/2)**(arb(n)/2)
        assert base > 0
        assert arb(r['upper']) < arb('.265')*base
        if n >= 1054:
            assert arb(r['upper']) < base/4
        if n == 1053:
            assert arb(r['upper']) > base/4
    print('PASS 4000 exact endpoint comparisons below .265')
    print('PASS 3043 exact endpoint comparisons below .25')
    ratios = {n: Decimal(r['upper'])/Decimal(old[n]['upper']) for n,r in new.items()}
    for op in (min,max):
        j = op(ratios,key=ratios.get)
        print('Ratio to previous weighted CSV endpoint',j,ratios[j])
    # Historical comparison only. Requires git history, unlike all proof checks.
    try:
        text = subprocess.check_output(['git','show','59c8f90:results.csv'],cwd=root,text=True)
    except (OSError,subprocess.CalledProcessError):
        print('Historical inventory unavailable')
    else:
        results = table(text.splitlines())
        hits = [n for n,r in new.items() if Decimal(r['upper']) <
                Decimal(results[n]['density_strict_upper'])]
        print('Improvements vs 59c8f90',len(hits),min(hits),max(set(new)-set(hits)))
        assert len(hits) == 3878 and min(hits) == 166 and max(set(new)-set(hits)) == 227
