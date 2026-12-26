"""Reevaluate endpoint data with the interpolation in interpolate.md.

Run check.py first to verify the endpoints themselves.
All reported ratios here are descriptive.
"""
from check import Path, csv, blocks, sys, D
from flint import arb as A, ctx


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
                baseline = dict(blocks.bounds(row,False))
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
