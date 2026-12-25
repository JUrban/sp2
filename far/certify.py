"""Check compact cyclic-kernel bounds in dimensions 129 and higher."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import sys

from flint import arb, ctx, fmpq as Q

from comparison import cohn_zhao
from signs import angular_polynomial, positive_ray
from triangles import verify_triangles

HERE = Path(__file__).resolve().parent
RESEARCH = HERE.parent / "external" / "alexlegeartis_SpherePackings" / "research"
sys.path.insert(0, str(RESEARCH))
from compact_profiles_20261212 import verify as base


def evaluate(certificate):
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    n = certificate["dimension"]
    assert isinstance(n, int) and n >= 129
    c, knots, values, coefficients = [
        list(map(Q, certificate[name]))
        for name in ("gegenbauer", "knots", "phi", "laguerre")
    ]
    assert len(c) >= 2 and len(knots) >= 2 and len(coefficients) >= 2
    ctx.prec = max(768, 2 * n)
    scale = Q(certificate["s0"])
    charge = Q(certificate["C"])
    amplitude = Q(certificate.get("amplitude", 1))
    assert scale > 0 and charge > 0 and amplitude > 0
    physical, fourier = base.polynomials(n, coefficients)
    assert physical(0) > 0 and fourier(0) > 0
    tail = 4 * (len(coefficients) - 1) + 2 * n + 40
    positive_ray(fourier, Q(0), tail)
    positive_ray(-physical, (1 + knots[-1]) * scale, tail)

    normalization = arb(sum(c))
    assert normalization > 0
    pairs = 0
    for left, right, intercept, slope in base.segments(knots, values):

        def cap(v):
            h = amplitude * (-intercept - slope * (v - 1)).exp()
            return h * (2 - h) / normalization, -2 * slope * h * (1 - h) / normalization

        pairs += base.pair(physical, scale, charge, cap, 1 + left, 1 + right)

    power = arb(n) / 2
    objective = arb((physical(0) + charge) / fourier(0))
    density = objective * (arb(scale) / 8) ** power / (1 + power).gamma()
    center = objective * (arb(scale) / (8 * arb.pi())) ** power

    ctx.prec = max(256, n + 96)
    angular = angular_polynomial(n, c)
    triangles = verify_triangles(angular, knots, values, base.segments)
    return density, center, triangles, pairs


def replay(row):
    n = row["dimension"]
    raw = (HERE / "certificates" / f"d{n}.json").read_bytes()
    assert sha256(raw).hexdigest() == row["sha256"]
    certificate = json.loads(raw)
    assert certificate["dimension"] == n
    density, center, triangles, pairs = evaluate(certificate)
    upper = row["density_upper"]
    assert 0 < density < arb(base.rational(upper))
    assert 0 < center < arb(base.rational(row["center_upper"]))
    degree, classical = cohn_zhao(n)
    assert degree == row["cohn_zhao_degree"]
    assert arb(base.rational(upper)) < classical < arb(base.rational(row["cohn_zhao_upper"]))
    return f"{n}D PASS  density < {upper}  triangles={triangles} pairs={pairs}"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dimensions", nargs="*", type=int)
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    rows = json.loads((HERE / "results.json").read_text())
    dims = [row["dimension"] for row in rows]
    assert dims == sorted(set(dims))
    if args.jobs < 1 or set(args.dimensions) - set(dims):
        parser.error("Choose a positive job count and dimensions from results.json")
    selected = [row for row in rows if not args.dimensions or row["dimension"] in args.dimensions]
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        for report in pool.map(replay, selected):
            print(report, flush=True)
    print(f"PASS  {len(selected)} unrestricted density bounds")


if __name__ == "__main__":
    main()
