"""Generate high-dimensional compact cyclic-kernel certificates."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
import json
from pathlib import Path
import sys

import numpy as np
from flint import fmpq as Q, fmpq_poly as Poly
from scipy.special import roots_jacobi

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "beyond"))
import search as compact

T = Poly([0, 1])
CAP = Q(1, 2)


def jacobi_sequence(a, b, degree):
    """Build the standard Jacobi polynomials with the three-term recurrence."""
    total = a + b
    polys = [Poly([1]), ((total + 2) * T + a - b) / 2]
    for k in range(2, degree + 1):
        m = 2 * k + total
        next_poly = (
            (m - 1) * (m * (m - 2) * T + a * a - b * b) * polys[-1]
            - 2 * (k + a - 1) * (k + b - 1) * m * polys[-2]
        ) / (2 * k * (k + total) * (m - 2))
        polys.append(next_poly)
    return polys


def seed(n):
    alpha = Q(n - 3, 2)
    candidates = []
    for even in (False, True):
        a, b = alpha + 1, alpha + int(even)
        k = 1
        while roots_jacobi(k, float(a), float(b))[0][-1] < 0.5:
            k += 1
        g = compact.gegenbauer(n, 2 * (k + 3))
        polys = jacobi_sequence(a, b, k + 3)
        for j in range(max(1, k - 3), k + 4):
            p, q = polys[j], polys[j - 1]
            kernel, remainder = divmod(p * q(CAP) - q * p(CAP), T - CAP)
            assert remainder == 0
            polynomial = (T - CAP) * kernel**2
            if even:
                polynomial *= T + 1
            c = compact.expand(polynomial, g)
            if c[0] > 0 and min(c) >= 0:
                c[0] *= Q(9999, 10000)
                candidates.append([v / c[0] for v in c])
    if not candidates:
        raise ValueError("No nonnegative Gegenbauer expansion was found")
    return min(candidates, key=sum)


def profile(n, c):
    _, x, f = compact.optimizer.design(n, np.array(list(map(float, c))), N=44, safety=0.0011)
    knots, values = (list(map(Fraction, array)) for array in (x, f))
    for i in range(2, len(values)):
        slope = (values[i - 1] - values[i - 2]) / (knots[i - 1] - knots[i - 2])
        values[i] = max(values[i], values[i - 1] + slope * (knots[i] - knots[i - 1]))
    return dict(
        dimension=n, gegenbauer=list(map(str, c)),
        knots=list(map(str, knots)), phi=list(map(str, values)),
    )


def run(args):
    n, directory, weight, radial_options, reserve, interpolation, row_scale = args
    try:
        angular = seed(n)
        if weight is not None:
            if reserve is None:
                angular = compact.refine_coefficients(n, angular, weight)
            else:
                from angular_fit import refine

                angular = refine(n, angular, weight, reserve)
        angular_profile = profile(n, angular)
    except (ValueError, AssertionError, IndexError) as error:
        print(f"{n}D weight {weight}, angular search failed {error!r}", flush=True)
        return
    method = "analytic" if weight is None else f"refined-{weight}"
    print(f"{n}D {method}, angular degree {len(angular)-1}, B={float(sum(angular)):.8g}", flush=True)
    (directory / f"angular-{n}-{method}.json").write_text(json.dumps(angular_profile, indent=2) + "\n")
    for degree, offset in radial_options:
        try:
            scale = round(0.8 * n + 5 + offset, 1)
            if interpolation or n >= 180:
                from radial import fit

                candidate, estimate = fit(
                    angular_profile, scale, degree, 2e-8, "simplex", row_scale,
                    moments=True, interpolation=True, moment_exponent=0.07,
                )
                method_label = f"{method}-interpolation-{row_scale:g}"
            else:
                candidate, estimate = compact.fit(angular_profile, scale, degree, 2e-8)
                method_label = method
            path = directory / f"d{n}-{method_label}-{degree}-{offset}.json"
            path.write_text(json.dumps(candidate, indent=2) + "\n")
            print(f"{n}D {method} degree {degree}, offset {offset}, estimate {estimate:.16g}", flush=True)
        except (ValueError, AssertionError) as error:
            print(f"{n}D {method} degree {degree}, offset {offset}, {error}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dimensions", nargs="+", type=int)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--weight", nargs="+", type=float)
    parser.add_argument("--analytic", action="store_true")
    parser.add_argument("--small-degree", action="store_true")
    parser.add_argument("--angular-reserve", type=float)
    parser.add_argument("--interpolate", action="store_true")
    parser.add_argument("--row-scale", type=float, default=32.0)
    args = parser.parse_args()
    if args.jobs < 1 or any(n < 129 for n in args.dimensions):
        parser.error("Choose a positive job count and dimensions of at least 129")
    args.out.mkdir(parents=True, exist_ok=True)
    options = [(71, 10), (61, 8), (51, 10), (41, 12)]
    if args.small_degree:
        options = [(51, 14), (41, 16), (41, 12), (31, 16), (51, 18), (61, 16)]
    weights = args.weight if args.weight else [1.0]
    if args.analytic:
        weights = [*weights, None]
    cases = (
        (n, args.out, weight, options, args.angular_reserve, args.interpolate, args.row_scale)
        for weight in weights for n in args.dimensions
    )
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        list(pool.map(run, cases))


if __name__ == "__main__":
    main()
