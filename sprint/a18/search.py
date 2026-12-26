"""Find new compact radial certificates. A failed trial produces no result."""
from decimal import Decimal
import argparse
import json
import time
from fit import fit, ff
from check import HERE, evaluate, previous, arb, base

DEST = HERE/'certificates'


def upwards(x):
    assert x > 0
    exponent = 15-Decimal(str(float(x))).adjusted()
    integer = (x*10**exponent).upper().ceil().unique_fmpz()
    result = str(Decimal(int(integer)).scaleb(-exponent))
    assert x < arb(base.rational(result))
    return result


def dimension(n, degree, offset, margin, refine):
    dest = DEST/f'd{n}.json'
    if dest.exists() and not refine:
        return
    old = previous()[n]
    current = json.loads(dest.read_text())['density_upper'] if dest.exists() else old
    if n == 51:
        scale = 42+offset
    elif n < 100:
        scale = round(.8*n+5+offset, 2)
    else:
        scale = round(.8*n+7+offset, 2)
    now = time.monotonic
    start = now()
    opts = (n, degree, scale, margin)
    try:
        witness, ratio = fit(*opts)
        fitted = now()
        if ratio*float(old) >= float(current):
            print('SKIP', opts, ratio, now()-start, flush=True)
            return
        value, _, rays, pairs = evaluate(witness)
        end = upwards(value)
        if Decimal(end) >= Decimal(current):
            print('SKIP', opts, ratio, now()-start, flush=True)
            return
        witness.update(density_upper=end, previous_upper=old, margin=str(margin))
        dest.write_text(json.dumps(witness, indent=2)+'\n')
        print('PASS', opts, end, ratio, ff(witness['amplitude']), rays, pairs, round(fitted-start, 2), round(now()-fitted, 2), flush=True)
    except Exception as error:
        print('FAIL', opts, repr(error)[:160], round(now()-start, 2), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('dims', nargs='*', type=int)
    parser.add_argument('--degree', type=int, required=True)
    parser.add_argument('--offset', type=float, default=0.)
    parser.add_argument('--margin', type=float, default=2e-8)
    parser.add_argument('--refine', action='store_true')
    args = parser.parse_args()
    DEST.mkdir(exist_ok=True)
    for n in args.dims or range(49, 280):
        dimension(n, args.degree, args.offset, args.margin, args.refine)
