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

import power51
from verify import kernel, previous_bounds, read
from compact_profiles_20261212 import search as optimizer


def floats(values):
    return np.array([float(Fraction(value)) for value in values])


def rational(value):
    return str(Fraction(value))


def approximate_density(n, scale, coefficients):
    transformed = coefficients[:-1:2].sum() - coefficients[1:-1:2].sum()
    volume = exp(n / 2 * log(scale / 8) - lgamma(1 + n / 2))
    return volume * coefficients.sum() / transformed


def fit_power51(degree, amplitude, offset, margin):
    source = power51.frozen()
    q = float(Fraction(source["q"]))
    charge = Fraction(source["s"])
    origin = floats(source["z"])
    mass = sum(a * np.array([floats(row) for row in block])
               for a, block in zip(floats(source["co"]), source["B"])) / q**2
    scale = 44.0 + offset
    knots = np.linspace(0, 6 / 13, 33)

    def cap(v):
        beta = np.maximum(0, (19 - 13 * v) / 6)
        features = amplitude * beta[:, None] ** np.array(source["powers"])
        diagonal = ((features @ mass) * features).sum(axis=1)
        cross = 2 * (features @ origin) / q
        return -(diagonal + cross) / float(charge)

    z = optimizer.solve(51, scale, cap, knots, d=degree, margin=margin)
    weight = Fraction(z[-1]) / charge
    amplitude = Fraction(amplitude)
    candidate = dict(
        dimension=51,
        kernel_kind="power51",
        s0=rational(scale),
        kernel_weight=str(weight * amplitude**2),
        origin=[str(Fraction(v) * weight * amplitude) for v in source["z"]],
        laguerre=list(map(rational, z[:-1])),
    )
    estimate = approximate_density(51, scale, z)
    return candidate, estimate


def fit(n, degree, amplitude, offset, margin, angular=None):
    candidate = {"dimension": n, "amplitude": rational(amplitude)}
    if angular is not None:
        source = read(angular)
        profile = source.get("kernel", source)
        for key in ("dimension", "gegenbauer", "knots", "phi", "split", "w", "k"):
            if key in profile:
                candidate.setdefault("kernel", {})[key] = profile[key]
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
    estimate = approximate_density(n, scale, z)
    return candidate, estimate


def run(args):
    n, degree, amplitude, offset, margin, angular, directory = args
    start = time.monotonic()
    label = f"d{n}-{degree}-{amplitude}-{offset}-{margin}"
    try:
        if n == 51 and angular is None:
            candidate, estimate = fit_power51(degree, amplitude, offset, margin)
        else:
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
