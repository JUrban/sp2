"""Reevaluate endpoint data with the interpolation in interpolate.md.

Run check.py first to verify the endpoints themselves.
All reported ratios here are descriptive.
"""
from check import Path, csv, blocks, sys
from flint import arb as A, ctx


def baseline_values(row):
    """Original radial block formula at commit 4c8dcc6."""
    lo, hi, k, trial, ranges = blocks.unpack(row)
    B = max(j+y+4 for j,_,y in ranges)
    assert 2000 <= lo < hi and 3*(B-3) <= lo-4
    a,b,q,r = (A(row[key]) for key in ('cost0','cost1','ray0','ray1'))
    for n in range(lo,hi+1):
        t = A(n-lo)/(hi-lo)
        rem = A((n-lo)*(hi-n))/(lo-5)**2
        cost = (1-t)*a+t*b+B*rem/2
        lam = ((1-t)*q+t*r-3*rem).exp()
        s = lam-(1-lam)*2/n
        assert A(1)/2<s<1
        yield n,(A(n)/2+1)*cost.exp()*((1-s)/2)**(A(n)/2)/A('1.885')


def values(row):
    lo, hi, k, trial, ranges = blocks.unpack(row)
    B = max(j+y+4 for j,_,y in ranges)
    assert 2000 <= lo < hi and 4*B <= lo-5
    a,b,q,r = (A(row[key]) for key in ('cost0','cost1','ray0','ray1'))
    scale = (A(hi-5)/(lo-5)).log()
    left, right = A(lo-5).sqrt()*q.exp(), A(hi-5).sqrt()*r.exp()
    for n in range(lo,hi+1):
        t = (A(n-5)/(lo-5)).log()/scale
        cost = (1-t)*a+t*b
        lam = ((1-t)*q+t*r).exp()
        stronger = ((1-t)*left+t*right)/A(n-5).sqrt()
        def finish(lam):
            assert 0<lam<1
            base = (1-lam)*(n+2)/(2*n)
            return (n+2)*cost.exp()*base**(A(n)/2)/A('3.77')
        yield n,finish(lam),finish(stronger)


def main():
    ctx.prec = 128
    for name in sys.argv[1:]:
        ratios = []
        first = None
        with Path(name).open() as f:
            for row in csv.DictReader(f):
                baseline = dict(baseline_values(row))
                for n,improved,stronger in values(row):
                    if first is None: first=n
                    if int(row['first'])<n<int(row['last']):
                        assert 0<stronger<improved<baseline[n]
                        ratios.append(float(stronger/baseline[n]))
                    else:
                        assert stronger.overlaps(improved) and stronger.overlaps(baseline[n])
        print(first,n,'strict interiors',len(ratios),'min / mean / max ratio to previous',
              *(round(z,7) for z in (min(ratios),sum(ratios)/len(ratios),max(ratios))),flush=True)


if __name__ == '__main__':
    main()
