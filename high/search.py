"""Numerically fit radial coefficients. Certificates are checked by verify.py."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from itertools import product
import json
from math import exp, lgamma, log
from pathlib import Path
import time

import numpy as np

from verify import RELEASE, kernel, previous_bounds, read
from compact_profiles_20261212 import search as optimizer
from two_shells_20261225 import discover


def floats(values):
    return np.array([float(Fraction(value)) for value in values])


def rational(value):
    return str(Fraction(value))


def fit(n, degree, amplitude, offset, margin, angular=None):
    candidate = {"dimension": n, "amplitude": rational(amplitude)}
    if angular is not None:
        source = read(angular)
        for key in ("dimension", "gegenbauer", "knots", "phi", "split", "w", "k"):
            if key in source:
                candidate.setdefault("kernel", {})[key] = source[key]
        candidate["kernel"]["dimension"] = n
        candidate["kernel"]["s0"] = source["s0"]
    source = kernel(n, candidate)
    c, knots, values = (floats(source[key]) for key in ("gegenbauer", "knots", "phi"))
    scale = float(Fraction(source["s0"])) + offset
    split = source.get("split")
    if split is not None:
        outer_linear = float(Fraction(source["w"][0]))
        outer_quadratic = float(Fraction(source["k"])) ** 2

    def cap(v):
        h = amplitude * np.exp(-np.interp(v - 1, knots, values))
        factor = 2 - h
        if split is not None:
            factor = np.where(v - 1 > knots[split] + 1e-10,
                              2 * outer_linear - outer_quadratic * h, factor)
        return np.where(v - 1 >= knots[-1] - 1e-10, 0, h * factor / c.sum())

    z = optimizer.solve(n, scale, cap, knots, d=degree, margin=margin)
    candidate.update(s0=rational(scale), C=rational(z[-1]), laguerre=list(map(rational, z[:-1])))
    transform_at_zero = z[:-1:2].sum() - z[1:-1:2].sum()
    volume = exp(n / 2 * log(scale / 8) - lgamma(1 + n / 2))
    estimate = volume * z.sum() / transform_at_zero
    return candidate, estimate


def run(args):
    n, degree, amplitude, offset, margin, angular, directory = args
    start = time.monotonic()
    label = f"d{n}-{degree}-{amplitude}-{offset}-{margin}"
    try:
        candidate, estimate = fit(n, degree, amplitude, offset, margin, angular)
        gain = 100 * (1 - estimate / float(previous_bounds()[n]))
        if gain > 0:
            (directory / f"{label}.json").write_text(json.dumps(candidate, indent=2) + "\n")
        print(f"{label} {estimate:.16g} {gain:.8g}% {time.monotonic()-start:.1f}s", flush=True)
    except (ValueError, AssertionError) as error:
        print(f"{label} failed {error!r}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dimensions", nargs="+", type=int)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--degree", nargs="+", type=int, default=[135])
    parser.add_argument("--amplitude", nargs="+", type=float, default=[1.0])
    parser.add_argument("--offset", nargs="+", type=float, default=[0.0])
    parser.add_argument("--margin", type=float, default=3e-9)
    parser.add_argument("--angular", type=Path)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    cases = ((n, d, a, dt, args.margin, args.angular, args.out)
             for n, d, a, dt in product(args.dimensions, args.degree, args.amplitude, args.offset))
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        for _ in pool.map(run, cases):
            pass


if __name__ == "__main__":
    main()
