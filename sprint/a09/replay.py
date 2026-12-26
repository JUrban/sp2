"""Rigorous verification of independent shell blocks, supports and radial fits.

Use Python with assertions and python-flint. Does not import numerical optimizers.
"""
import argparse
import csv
from decimal import Decimal
from hashlib import sha256
import json
from pathlib import Path
import sys

from flint import fmpq as Q, arb, ctx

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / 'bounds'))
from inputs import ref, data
from counts import validate, signature, counts
from verify import radial

DIMS = [n for n in range(9, 49) if n != 24]

if not __debug__:
    raise RuntimeError('Assertions are required for checking the witnesses.')


def kernel(w):
    source = data(w['n'])[0]
    keys = ('knots', 'phi', 'gegenbauer')
    X, Y, c = [list(map(Q, w.get(key, source[key]))) for key in keys]
    assert len(X) == len(Y) and len(c) > 1
    # Checks increasing knots and nonnegative nondecreasing slopes on both shells.
    list(ref.base.segments(X, Y))
    return X, Y, c


def angular(w):
    n = w['n']
    X, Y, c = kernel(w)
    j = w['split']
    assert type(j) is int and 0 < j < len(X) - 1
    ctx.prec = 192
    P = ref.base.angular(n, c)
    mixed, ab = ref.independent(n, c, P, X, Y, j, w)
    # Three short sides only use this prefix. The mixed test uses the full profile.
    inner = ref.base.triangles(P, X[:j + 1], Y[:j + 1])
    return X, Y, j, ab, sum(c), inner + mixed


def verify(n):
    path = HERE / f'certificates/d{n}.json'
    raw = path.read_bytes()
    w = json.loads(raw)
    assert w['n'] == n and type(w['n']) is int
    prior = ref.read(ROOT / f'bounds/certificates/d{n}.json')
    assert w.get('extra', []) == prior.get('extra', [])
    model = angular(w)
    ctx.prec = 768
    den, pairs = radial(w, model, counts(n))
    upper = ref.rational(w['upper'])
    assert 0 < den < arb(upper) and upper < ref.rational(prior['upper'])
    gain = (1 - Decimal(w['upper']) / Decimal(prior['upper'])) * 10**6
    print(f'{n:2}D uses count list {signature(n)}', flush=True)
    print(f'{n:2}D radial and angular PASS < {w["upper"]} ({gain:.4f} ppm) '
          f'{model[-1]} triangle boxes {pairs} pair intervals and two rays', flush=True)
    return [n, w['upper'], prior['upper'], f'{gain:.7f}', w['split'],
            len(w['long']) - 1, len(w['laguerre']) - 1, sha256(raw).hexdigest()]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('dims', type=int, nargs='*')
    parser.add_argument('--table', action='store_true')
    parser.add_argument('--separate-counts', action='store_true',
                        help='Check the spherical counts separately with counts.py.')
    args = parser.parse_args()
    dims = args.dims or DIMS
    assert set(dims) <= set(DIMS)
    assert not args.table or not args.dims
    if 9 in dims:
        print('9D invokes the de Laat et al. published average count bound of 373.')
    if not args.separate_counts:
        validate(dims)
    rows = [verify(n) for n in dims]
    if args.table:
        with (ROOT / 'bounds/results.csv').open() as stream:
            old = {int(row['n']): row['upper'] for row in csv.DictReader(stream)}
        assert all(Decimal(row[2]) == Decimal(old[row[0]]) for row in rows)
        with (HERE / 'results.csv').open('w') as stream:
            out = csv.writer(stream, lineterminator='\n')
            out.writerow(['n', 'upper', 'bounds_upper', 'decrease_ppm', 'split',
                          'angular_degree', 'laguerre_degree', 'sha256'])
            out.writerows(rows)
    if args.separate_counts:
        print(f'PASS {len(rows)} angular and radial proofs. Check the matching count lists with counts.py.')
    else:
        print(f'PASS {len(rows)} unrestricted strict density bounds.')


if __name__ == '__main__':
    main()
