"""Interpolate radial polynomials using displaced double-root constraints."""

import argparse
from decimal import Decimal
import json
import math
from pathlib import Path
import time

from flint import arb, arb_mat, fmpq as Q, ctx
import numpy as np

from fit import vector, rat
from check import HERE, previous, evaluate
from sprint.a18.search import upwards, DEST


def export(m, degree, scale):
    """Retain the near-active points of a trial radial LP."""
    data = np.load(HERE / 'work' / f'mesh{m}-{degree}.npz')
    points = np.sort(data['points'][data['values'] > -1e-6])
    assert len(points) * 2 + 1 == degree
    path = HERE / f'pilot-{m}-{degree}.json'
    seed = dict(dimension=m, s0=scale, points=points.tolist())
    path.write_text(json.dumps(seed, indent=2) + '\n')


def solve(n, points, s, epsilon=1e-15):
    """Floating-point discovery only. The proof checks the rounded output."""
    degree = 2 * len(points) + 1
    ctx.prec = max(320, degree)
    rows = [[(-1)**i for i in range(degree + 1)]]
    rhs = [arb(1)]
    for t in np.r_[s, points]:
        u = abs(t)
        v = vector(n, degree, u)
        logw = (n/2 - 1) * math.log(u) - u/2 - math.lgamma(n/2) - n/2 * math.log(2)
        scale = arb(logw).exp()
        if t < 0:
            v = [x * (-1)**i for i, x in enumerate(v)]
        rows.append([x * scale for x in v])
        # Suppress the imposed displacement beyond the main oscillatory range.
        damp = math.exp(-0.25 * max(0, u - 4*degree - 1.3*n))
        rhs.append(arb(epsilon * damp * (-1 if t > 0 else 1)))
        if t != s:
            sign = -1 if t < 0 else 1
            g = scale / arb(u)
            # Laguerre identity u L'_j(u) = j (L_j(u) - L_{j-1}(u)).
            derivative = [i * (v[i] - sign*v[i-1]) * g for i in range(1, degree+1)]
            rows.append([arb(0)] + derivative)
            rhs.append(arb(0))
    z = arb_mat(rows).solve(arb_mat([[v] for v in rhs]), algorithm="approx")
    grid = 2**280
    coefficients = [Q((u.mid()*grid).floor().unique_fmpz(), grid) for u in z.entries()]
    return dict(
        dimension=n, s0=rat(s), C="0", amplitude="1", laguerre=list(map(str, coefficients)),
        physical_cuts=[rat(t) for t in sorted(points) if t > 0],
        fourier_cuts=[rat(-t) for t in sorted(points, reverse=True) if t < 0],
    )


def interpolate(n, pilot, second, delta, extra=None):
    """Match the physical and Fourier nodes separately in increasing radius."""
    diff = n - pilot["dimension"]
    points = np.array(pilot["points"])
    if second is None:
        points += np.sign(points) * diff * delta
        return points, round(pilot["s0"] + diff * delta, 6)
    weight = diff / (second["dimension"] - pilot["dimension"])
    other = np.array(second["points"])
    paired = []
    for sign in (-1, 1):
        a = np.sort(abs(points[sign*points > 0]))
        b = np.sort(abs(other[sign*other > 0]))
        length = min(len(a), len(b))
        paired.extend(sign * ((1-weight)*a[:length] + weight*b[:length]))
    if extra is not None:
        paired.append(extra)
    s = (1-weight) * pilot["s0"] + weight * second["s0"]
    return np.sort(paired), round(s, 6)


def generate(n, pilot, delta=.72, write=False, second=None, extra=None):
    old = previous()[n]
    dest = DEST / f'd{n}.json'
    current = json.loads(dest.read_text())['density_upper'] if write and dest.exists() else old
    points, s = interpolate(n, pilot, second, delta, extra)
    start = time.monotonic()
    try:
        witness = solve(n, points, s)
        z = list(map(Q, witness['laguerre']))
        volume = math.exp(n/2 * math.log(s/8) - math.lgamma(1+n/2))
        est = float(sum(z)/(sum(z[::2])-sum(z[1::2]))) * volume
        elapsed = time.monotonic() - start
        print(n, 'estimated ratio', est/float(old), 'time', round(elapsed, 3), flush=True)
        if not 0 < est < float(current):
            return
        value, _, rays, _ = evaluate(witness)
        end = upwards(value)
        print('PASS', n, end, 'ratio', est/float(old), 'rays', rays,
              'time', round(time.monotonic()-start, 3), flush=True)
        if write and Decimal(end) < Decimal(current):
            witness.update(density_upper=end, previous_upper=old)
            dest.write_text(json.dumps(witness, indent=2) + '\n')
    except Exception as error:
        print('FAIL', n, type(error), str(error)[:150], flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('pilot', type=Path)
    parser.add_argument('dims', nargs='+', type=int)
    parser.add_argument('--second', type=Path)
    parser.add_argument('--delta', type=float, default=.72)
    parser.add_argument('--extra', type=float, help='Additional trial root after matching')
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    pilot = json.loads(args.pilot.read_text())
    second = json.loads(args.second.read_text()) if args.second else None
    for n in args.dims:
        generate(n, pilot, args.delta, args.write, second, args.extra)
