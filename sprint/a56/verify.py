"""Independent Cohn–Elkies radial witness checker using python-flint."""
from decimal import Decimal
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from pathlib import Path
import argparse
import csv
import json

from flint import arb, arb_poly, ctx, fmpq as Q, fmpz_poly

HERE = Path(__file__).resolve().parent
DEST = HERE / 'certificates'

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def polynomials(n, z):
    """Laguerre sums via two integer binomial transforms."""
    trans = fmpz_poly([1, -1])
    physical = fmpz_poly(z)(trans)
    fourier = fmpz_poly([(-1)**i * a for i, a in enumerate(z)])(trans)
    scale = [arb(1)]
    for k in range(len(z)-1):
        scale.append(scale[-1]*2/(n+2*k))
    return tuple(arb_poly([s*t for s, t in zip(scale, p.coeffs())])
                 for p in (physical, fourier))


def ray(p, start, cuts, batch=6, bits=192):
    """Adapted from a18/check.py. Test compact intervals and the final ray."""
    assert p(start) > 0 and p[p.degree()] > 0
    shift = arb_poly([1, 2])
    stack = []
    cuts = list(cuts)
    if start == 0 and cuts:
        end = cuts.pop(0)
        assert end > start
        q = p(arb_poly([0, arb(end)]))
        interval = arb_poly(q.coeffs()[::-1])(arb_poly([1, 1]))
        stack.append((interval, 0))
        start = end
    for i in range(0, len(cuts), batch):
        origin = start
        ends = cuts[i:i+batch]
        span = ends[-1] - origin
        polynomial = p(arb_poly([arb(origin), arb(span)]))
        with ctx.workprec(bits):
            terms = polynomial.coeffs()
            lower = 144+int(span)//3
            if len(terms) > lower:
                # The discarded tail is at least -x^lower sum |a_i| on [0,1].
                truncated = terms[:lower] + [-sum(map(abs, terms[lower:]))]
                translated = arb_poly(truncated)
            else:
                translated = polynomial
            for end in ends:
                assert end > start
                q = translated(arb_poly([arb((start-origin)/span), arb((end-start)/span)]))
                interval = arb_poly(q.coeffs()[::-1])(arb_poly([1, 1]))
                stack.append((interval, 0))
                start = end
    stack.append((p(arb_poly([arb(start), 1])), 0))
    leaves = 0
    with ctx.workprec(bits):
        while stack:
            q, depth = stack.pop()
            values = q.coeffs()
            assert values[0] > 0 and values[-1] > 0 and depth < 64, (values[0], values[-1], depth)
            if all(a > 0 for a in values):
                leaves += 1
            else:
                stack.append((q(shift), depth+1))
                stack.append((arb_poly(values[::-1])(shift), depth+1))
    return leaves


def evaluate(record):
    n = record['dimension']
    z = record['laguerre']
    s = Q(record['s0'])
    assert type(n) == int and n >= 1 and s > 0
    assert len(z) >= 2 and z[-1] and all(type(v) == int for v in z)
    ctx.prec = max(768, 3*len(z)+96)
    p, h = polynomials(n, z)
    assert p(0) > 0 and h(0) > 0
    leaves = ray(h, Q(0), map(Q, record['fourier_cuts']))
    leaves += ray(-p, s, map(Q, record['physical_cuts']))
    a = arb(n)/2
    return p(0)/h(0) * (arb(s)/8)**a / (a+1).gamma(), leaves


def rational(t):
    return Q(*Decimal(t).as_integer_ratio())


def previous():
    data = (HERE.parent/'a06'/'certificates.csv').read_bytes()
    assert sha256(data).hexdigest() == '9114f3ab1078556be4b7901dc65415832114263fd487411c8228c70a4846f9dc'
    return {int(row['dimension']): row['upper'] for row in csv.DictReader(data.decode().splitlines())}


def metadata(n, old, record, data):
    assert record['dimension'] == n
    bound = record['upper']
    assert 0 < rational(bound) < rational(old)
    ratio = Decimal(old)/Decimal(bound)
    return dict(dimension=n, upper=bound, previous_upper=old,
                improvement=f'{ratio:.10g}', degree=len(record['laguerre'])-1,
                sha256=sha256(data).hexdigest())


def replay(n, old):
    data = (DEST/f'd{n}.json').read_bytes()
    record = json.loads(data)
    row = metadata(n, old, record, data)
    density, leaves = evaluate(record)
    assert 0 < density < arb(rational(row['upper']))
    return row, leaves


def write_table(table, results):
    with table.open('w') as file:
        writer = csv.DictWriter(file, fieldnames=results[0], lineterminator='\n')
        writer.writeheader()
        writer.writerows(results)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dimensions", type=int, nargs="*")
    parser.add_argument("--write", action="store_true", help="Write the table after replay")
    parser.add_argument("--jobs", type=int, default=1, help="Number of replay workers")
    args = parser.parse_args()
    dims = sorted(int(path.stem[1:]) for path in DEST.glob('d*.json'))
    assert dims and (not args.write or not args.dimensions)
    old = previous()
    chosen = args.dimensions or dims
    bounds = [old[n] for n in chosen]
    results = []

    def collect(stream):
        for row, leaves in stream:
            results.append(row)
            print(f"{row['dimension']}D PASS  density < {row['upper']}  "
                  f"leaves={leaves}  improvement={row['improvement']}x", flush=True)

    if args.jobs == 1:
        collect(map(replay, chosen, bounds))
    else:
        with ProcessPoolExecutor(max_workers=args.jobs) as executor:
            collect(executor.map(replay, chosen, bounds))
    table = HERE / 'results.csv'
    if args.write:
        write_table(table, results)
    with table.open() as file:
        rows = list(csv.DictReader(file))
    assert [int(row['dimension']) for row in rows] == dims
    lookup = {int(row['dimension']): row for row in rows}
    for row in results:
        assert lookup[row['dimension']] == {k: str(v) for k, v in row.items()}
    print(f'PASS  {len(results)} strict density improvements')


if __name__ == '__main__':
    main()
