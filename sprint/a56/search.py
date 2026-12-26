"""Generate large radial Hermite fits. Every saved certificate passes verify.evaluate."""
import argparse
from decimal import Decimal
import json
from pathlib import Path
import sys
import time

from flint import fmpq as Q, arb
from verify import DEST, HERE, evaluate, rational, previous

A18 = HERE.parent/'a18'
sys.path.insert(0,str(A18))
from hermite import interpolate
from nodes import solve


def pilot(n, degree):
    path = f'pilot-{n}-{degree}.json'
    return json.loads(((A18 if n <= 279 else HERE)/path).read_text())


def upwards(x):
    assert x > 0
    exponent = 15 - int((x.log()/arb(10).log()).floor().unique_fmpz())
    integer = (x*10**exponent).upper().ceil().unique_fmpz()
    result = str(Decimal(int(integer)).scaleb(-exponent))
    assert x < arb(rational(result))
    return result


def generate(n, p1, p2, old, write=False, bits=96, precision=320):
    points, s = interpolate(n, p1, p2, None)
    destination = DEST/f'd{n}.json'
    current = json.loads(destination.read_text())['upper'] if write and destination.exists() else old
    now = time.monotonic
    start = now()
    witness = solve(n, points, s, precision, bits)
    mid = now()
    z = witness["laguerre"]
    a = arb(n)/2
    estimate = arb(sum(z))/(sum(z[::2])-sum(z[1::2])) * (arb(Q(witness['s0']))/8)**a / (a+1).gamma()
    ratio = float(estimate/arb(rational(old)))
    degree = len(z)-1
    print('FIT', n, degree, ratio, round(mid-start,3), flush=True)
    if not 0 < estimate < arb(rational(current)):
        return
    value, leaves = evaluate(witness)
    upper = upwards(value)
    print('PASS', n, degree, upper, ratio, leaves, round(now()-mid,3), flush=True)
    if write and Decimal(upper) < Decimal(current):
        witness['upper'] = upper
        DEST.mkdir(exist_ok=True)
        destination.write_text(json.dumps(witness, indent=2)+'\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('degree', type=int)
    parser.add_argument('first', type=int)
    parser.add_argument('second', type=int)
    parser.add_argument('dims', nargs='+', type=int)
    parser.add_argument('--bits', type=int, default=96)
    parser.add_argument('--precision', type=int, default=320)
    parser.add_argument('--extra-first', type=float, help='Extra signed node at the first pilot')
    parser.add_argument('--extra-second', type=float, help='Extra signed node at the second pilot')
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    p1, p2 = (pilot(n, args.degree) for n in (args.first, args.second))
    for data, extra in ((p1, args.extra_first), (p2, args.extra_second)):
        if extra is not None:
            data['points'].append(extra)
    old = previous()
    for n in args.dims:
        try:
            generate(n, p1, p2, old[n], args.write, args.bits, args.precision)
        except Exception as error:
            print('FAIL', n, type(error), str(error)[:160], flush=True)
