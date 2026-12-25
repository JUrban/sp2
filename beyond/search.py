"""Generate compact cyclic-kernel candidates from exact Jacobi polynomials."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from math import exp, lgamma, log
from pathlib import Path
import json

import highspy
import numpy as np
from flint import ctx, fmpq as Q, fmpq_poly as Poly

from verify import base
from compact_profiles_20261212 import search as optimizer
from two_shells_20261225 import discover

T = Poly([0, 1])
CAP = Q(1, 2)


def binomial(a, k):
    value = Q(1)
    for i in range(k):
        value *= (a - i) / (i + 1)
    return value


def jacobi(a, b, j):
    return sum(
        (binomial(j + a, i) * binomial(j + b, j - i) * (T - 1) ** (j - i) * (T + 1) ** i
         for i in range(j + 1)),
        Poly([]),
    ) / 2**j


def gegenbauer(n, degree):
    polynomials = [Poly([1]), T]
    for k in range(1, degree):
        next_poly = ((2 * k + n - 2) * T * polynomials[-1] - k * polynomials[-2]) / (k + n - 2)
        polynomials.append(next_poly)
    return polynomials


def expand(polynomial, basis):
    coefficients = []
    for j in range(polynomial.degree(), -1, -1):
        a = polynomial[j] / basis[j][j]
        coefficients.append(a)
        polynomial -= a * basis[j]
    assert polynomial == 0
    return coefficients[::-1]


def angular_coefficients(n):
    """Choose a Levenshtein candidate by checking its rational expansion."""
    a = Q(n - 3, 2)
    g = gegenbauer(n, 52)
    candidates = []
    for even_degree in (False, True):
        polynomials = [jacobi(a + 1, a + int(even_degree), j) for j in range(27)]
        for k in range(10, 27):
            p, q = polynomials[k], polynomials[k - 1]
            kernel, remainder = divmod(p * q(CAP) - q * p(CAP), T - CAP)
            assert remainder == 0
            polynomial = (T - CAP) * kernel**2
            if even_degree:
                polynomial *= 1 + T
            coefficients = expand(polynomial, g)
            if coefficients[0] > 0 and min(coefficients) >= 0:
                # The constant decrement makes all angular signs strictly negative.
                coefficients[0] *= Q(9999, 10000)
                candidates.append([v / coefficients[0] for v in coefficients])
    return min(candidates, key=sum)


def refine_coefficients(n, seed, weight):
    """Repair numerical angular fits with exact nonpositive polynomials."""
    initial = np.r_[np.array(list(map(float, seed))), np.zeros(6)]
    fitted = optimizer.adjust(n, initial, weight)
    c = [base.rational(Fraction(v)) for v in fitted]
    basis = gegenbauer(n, len(c) - 1)
    corrections = []
    for degree in range(10, len(c) - 1, 2):
        coeffs = expand(T**degree * (T - CAP), basis)
        corrections.append((degree, coeffs + [Q(0)] * (len(c) - len(coeffs))))

    for _ in range(6):
        positive_maxima = discover.maxima(n, c)
        if not positive_maxima:
            normalized = [a / c[0] for a in c]
            ctx.prec = 256
            base.angular(n, normalized)
            return normalized
        near = max([0.0, *[y for t, y in positive_maxima if t >= -0.41]])
        far = [(t, y) for t, y in positive_maxima if t < -0.41]
        c[0] -= base.rational(Fraction(3 * near + 2e-6))
        if c[0] <= 0:
            raise ValueError("Angular constant margin exhausted")
        if not far:
            continue
        candidates = []
        for degree, correction in corrections:
            scale = 2.1 * max((y + 1e-5) / ((0.5 - t) * t**degree) for t, y in far)
            exact = base.rational(Fraction(scale))
            repaired = [a + exact * b for a, b in zip(c, correction)]
            if repaired[0] > 0 and min(repaired) >= 0:
                candidates.append(repaired)
        if not candidates:
            raise ValueError("No correction preserved Gegenbauer positivity")
        c = min(candidates, key=lambda a: sum(a) / a[0])
    raise ValueError("Angular refinement did not converge")


def angular_profile(n, weight=None):
    exact = angular_coefficients(n)
    if weight is not None:
        exact = refine_coefficients(n, exact, weight)
    c, x, f = optimizer.design(n, np.array(list(map(float, exact))), N=44, safety=0.0011)
    knots, values = (list(map(Fraction, array)) for array in (x, f))
    for i in range(2, len(values)):
        left_slope = (values[i - 1] - values[i - 2]) / (knots[i - 1] - knots[i - 2])
        values[i] = max(values[i], values[i - 1] + left_slope * (knots[i] - knots[i - 1]))
    return dict(
        dimension=n, gegenbauer=list(map(str, exact)),
        knots=list(map(str, knots)), phi=list(map(str, values)),
    )


def bounded_lp(objective, equality, margin, extra):
    """Use bounded simplex variables to keep the numerical radial solve scaled."""
    solver = highspy.Highs()
    count = len(objective)
    indices = np.arange(count, dtype=np.int32)
    for name, value in {
        "output_flag": False, "threads": 1, "presolve": "on", "solver": "simplex",
        "small_matrix_value": 1e-12, "dual_feasibility_tolerance": 1e-10,
        "primal_feasibility_tolerance": 1e-10,
    }.items():
        solver.setOptionValue(name, value)
    solver.addVars(
        count, np.r_[np.full(count - extra, -10000.0), np.zeros(extra)], np.full(count, 10000.0)
    )
    solver.changeColsCost(count, indices, objective)
    solver.addRow(1.0, 1.0, count, indices, equality)

    def cut(rows):
        m = len(rows)
        solver.addRows(
            m, np.full(m, -np.inf), np.full(m, -margin), m * count,
            np.arange(0, m * count, count, dtype=np.int32), np.tile(indices, m), rows.ravel(),
        )
        solver.run()
        if solver.getModelStatus() != highspy.HighsModelStatus.kOptimal:
            raise ValueError(solver.getModelStatus())
        solution = solver.getSolution()
        stale = np.flatnonzero(np.asarray(solution.row_value[1:]) < -max(1e-5, margin * 100))
        solver.deleteRows(len(stale), (stale + 1).astype(np.int32))
        return np.asarray(solution.col_value)

    return cut


def fit(profile, scale, degree, margin):
    n = profile["dimension"]
    c, x, f = [np.array([float(Fraction(t)) for t in profile[key]])
               for key in ("gegenbauer", "knots", "phi")]
    normalization = c.sum()

    def cap(v):
        h = np.exp(-np.interp(v - 1, x, f))
        return np.where(v - 1 >= x[-1] - 1e-10, 0, h * (2 - h) / normalization)

    optimizer.lp = bounded_lp
    z = optimizer.solve(n, scale, cap, x, d=degree, margin=margin)
    ratio = z.sum() / (z[:-1:2].sum() - z[1:-1:2].sum())
    estimate = exp(n / 2 * log(scale / 8) - lgamma(1 + n / 2)) * ratio
    candidate = {
        **profile, "s0": str(Fraction(scale)), "C": str(Fraction(z[-1])),
        "laguerre": list(map(str, map(Fraction, z[:-1]))),
    }
    return candidate, estimate


def run(args):
    n, directory, weight = args
    try:
        profile = angular_profile(n, weight)
    except (ValueError, AssertionError) as error:
        print(f"{n}D angular search failed {error!r}", flush=True)
        return
    for degree, offset in [(71, 10), (61, 8), (51, 10), (41, 12)]:
        try:
            candidate, estimate = fit(profile, round(0.8 * n + 5 + offset, 1), degree, 2e-8)
            method = "analytic" if weight is None else f"refined-{weight}"
            path = directory / f"d{n}-{method}-{degree}-{offset}.json"
            path.write_text(json.dumps(candidate, indent=2) + "\n")
            print(f"{n}D degree {degree}, offset {offset}, estimate {estimate:.16g}", flush=True)
        except ValueError as error:
            print(f"{n}D degree {degree}, offset {offset}, {error}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dimensions", nargs="+", type=int)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--angular-weight", type=float)
    args = parser.parse_args()
    if args.jobs < 1 or any(n < 97 or n > 128 for n in args.dimensions):
        parser.error("Choose a positive job count and dimensions from 97 through 128")
    args.out.mkdir(parents=True, exist_ok=True)
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        list(pool.map(run, ((n, args.out, args.angular_weight) for n in args.dimensions)))


if __name__ == "__main__":
    main()
