"""Rigorous replay of weighted interpolation searches.

Only the verified angular inputs and the rational witnesses are needed.
The discovery code and numerical interpolation are deliberately not imported.
"""

import argparse
import csv
from decimal import Decimal
from hashlib import sha256
import json
from pathlib import Path
import sys

from flint import arb, arb_poly, ctx, fmpq as Q

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / 'far'))
sys.path.insert(0, str(ROOT / 'high'))
sys.path.insert(0, str(ROOT))
from far import certify
from high import verify as high
from high import power51

base = certify.base

if not __debug__:
    raise RuntimeError('Assertions must be enabled')


def source_data(n):
    directory = 'high' if n <= 96 else 'beyond' if n <= 128 else 'far'
    root = ROOT / directory
    rows = json.loads((root / 'results.json').read_text())
    row = next(item for item in rows if item['dimension'] == n)
    data = (root / 'certificates' / f'd{n}.json').read_bytes()
    assert sha256(data).hexdigest() == row['sha256']
    source = json.loads(data)
    assert source['dimension'] == n
    if n == 51:
        assert row['kernel_sha256'] == power51.FROZEN_HASH
        trace = (power51.SOURCE / power51.TRACE).read_bytes()
        assert sha256(trace).hexdigest() == power51.TRACE_HASH
        return source
    if n <= 96:
        if 'kernel' not in source:
            kernel = (high.RELEASE / 'certificates' / f'd{n}.json').read_bytes()
            assert sha256(kernel).hexdigest() == row['kernel_sha256']
        source = high.kernel(n, source)
    return source


def previous():
    data = (HERE / 'baseline.csv').read_bytes()
    assert sha256(data).hexdigest() == '71cf111e14689e1de29b492363aeb6ea5c809191edc115db681b7fe40e32b9c2'
    rows = csv.DictReader(data.decode().splitlines())
    bounds = {int(row['dimension']): row['density_strict_upper'] for row in rows}
    assert sorted(bounds) == list(range(49, 280))
    return bounds


def ray(polynomial, left, n, anchors=()):
    """Prove strict positivity using affine changes and coefficient reversal."""
    assert polynomial(left) > 0 and polynomial.leading_coefficient() > 0
    poly = arb_poly(polynomial)
    stack = []
    for end in map(Q, anchors):
        assert end > left
        q = poly(arb_poly([arb(left), arb(end-left)]))
        interval = arb_poly(q.coeffs()[::-1])(arb_poly([1, 1]))
        stack.append((interval, 0))
        left = end
    stack.append((poly(arb_poly([arb(left), arb(n)])), 0))
    shift = arb_poly([1, 2])
    accepted = 0
    while stack:
        p, depth = stack.pop()
        values = p.coeffs()
        assert values[0] > 0 and values[-1] > 0 and depth < 64, (values[0], values[-1], depth)
        if all(a > 0 for a in values):
            accepted += 1
            continue
        stack.append((p(shift), depth+1))
        stack.append((arb_poly(values[::-1])(shift), depth+1))
    return accepted


def check_geometry(n, source):
    if n == 51:
        power51.geometry()
        return 53227
    c, x, f = [list(map(Q, source[key])) for key in ('gegenbauer', 'knots', 'phi')]
    ctx.prec = max(256, n+96)
    angular = certify.angular_polynomial(n, c)
    triangles = certify.verify_triangles(angular, x, f, base.segments)
    split = source.get('split', len(x))
    if split < len(x):
        k = Q(source['k'])
        cross = high.upstream.cross(n, c, list(map(Q, source['w'])), k)
        triangles += high.upstream.mixed(angular, cross, x, f, split, k)
    return triangles


def evaluate(record, geometry=False):
    n = record['dimension']
    assert isinstance(n, int) and 49 <= n <= 279
    z = list(map(Q, record['laguerre']))
    s = Q(record['s0'])
    assert len(z) >= 2 and s > 0
    ctx.prec = max(768, 3*len(z)+96)
    P, H = base.polynomials(n, z)
    assert P(0) > 0 and H(0) > 0
    C = Q(record['C'])
    t = Q(record['amplitude'])
    if C == 0:
        power = arb(n)/2
        density = arb(P(0)/H(0)) * (arb(s)/8)**power / (power+1).gamma()
        positive = ray(H, Q(0), n, record.get('fourier_cuts', []))
        negative = ray(-P, s, n, record.get('physical_cuts', []))
        return density, 0, positive+negative, 0

    assert C > 0 and t > 0
    source = source_data(n)
    triangles = check_geometry(n, source) if geometry else None
    if n == 51:
        block = power51.Matrix([list(map(Q, row)) for row in power51.frozen()['B'][0]])
        y = power51.Matrix([[Q(v)] for v in record['origin']])
        assert (y.transpose() * block.inv() * y)[0, 0] == C * Q(record['kernel_weight'])
        density, _, _, _, pairs = power51.evaluate(record, base)
        return density, triangles, 0, pairs

    ctx.prec = max(768, 3*len(z)+96)
    c, x, f = [list(map(Q, source[key])) for key in ('gegenbauer', 'knots', 'phi')]
    norm = arb(sum(c))
    assert norm > 0
    rays = ray(H, Q(0), n) + ray(-P, s*(1+x[-1]), n)
    split = source.get('split', len(x))
    pairs = 0
    for i, (left, right, intercept, slope) in enumerate(base.segments(x, f)):
        u, v = (1, 1) if i < split else (Q(source['w'][0]), Q(source['k'])**2)

        def cap(q):
            g = t * (-intercept - slope*(q-1)).exp()
            return g*(2*u-v*g)/norm, -2*slope*g*(u-v*g)/norm

        pairs += base.pair(P, s, C, cap, 1+left, 1+right)

    power = arb(n)/2
    density = arb((P(0)+C)/H(0)) * (arb(s)/8)**power / (power+1).gamma()
    return density, triangles, rays, pairs


def replay(n, old, geometry=False):
    data = (HERE / 'certificates' / f'd{n}.json').read_bytes()
    record = json.loads(data)
    assert record['dimension'] == n and record['previous_upper'] == old
    density, triangles, rays, pairs = evaluate(record, geometry)
    bound = record['density_upper']
    assert 0 < density < arb(base.rational(bound))
    assert base.rational(bound) < base.rational(old)
    ratio = Decimal(bound)/Decimal(old)
    method = 'Cohn-Elkies' if not Q(record['C']) else 'compact'
    print(f"{n}D PASS  density < {bound}  {method}  rays={rays} pairs={pairs} "
          f"triangles={triangles if triangles is not None else 'prior'}", flush=True)
    return dict(
        dimension=n, density_upper=bound, previous_upper=old,
        relative_decrease_ppm=f"{(1-ratio)*10**6:.9g}", method=method,
        degree=len(record['laguerre'])-1, sha256=sha256(data).hexdigest(),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dimensions", type=int, nargs="*")
    parser.add_argument("--geometry", action="store_true", help="Replay the original angular proof too")
    parser.add_argument("--geometry-through", type=int, default=279, help="Highest dimension for --geometry")
    parser.add_argument("--reuse-51", action="store_true", help="Use the prior geometry replay for 51D")
    parser.add_argument("--write", action="store_true", help="Write the table after replay")
    args = parser.parse_args()
    dims = sorted(int(path.stem[1:]) for path in (HERE/'certificates').glob("d*.json"))
    assert dims and (not args.write or not args.dimensions)
    old = previous()
    if args.write:
        assert dims == list(range(49, 280))
    results = []
    for n in args.dimensions or dims:
        geometry = args.geometry and n <= args.geometry_through and not (n == 51 and args.reuse_51)
        results.append(replay(n, old[n], geometry))
    table = HERE / "results.csv"
    if args.write:
        with table.open("w") as file:
            writer = csv.DictWriter(file, fieldnames=results[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(results)
    if table.exists():
        with table.open() as file:
            rows = {int(row["dimension"]): row for row in csv.DictReader(file)}
        assert sorted(rows) == dims
        for row in results:
            assert rows[row["dimension"]] == {k: str(v) for k, v in row.items()}
    print(f"PASS  {len(results)} strict density improvements")


if __name__ == "__main__":
    main()
