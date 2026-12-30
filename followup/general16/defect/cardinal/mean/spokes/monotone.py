"""Squared-radius derivative of C on [0,4], by Chebyshev interpolation and Arb.

The analytic input, quadrature and interpolation error bounds are in spokes.tex.
The check uses the two earlier spectrum series routines.
"""

from flint import ctx, arb
from pathlib import Path
from math import factorial
from multiprocessing import get_context
import importlib.util
import argparse

spec = importlib.util.spec_from_file_location(
    "kernel", Path(__file__).resolve().parents[1] / "check.py"
)
kernel = importlib.util.module_from_spec(spec)
spec.loader.exec_module(kernel)


def panel(j):
    result = []
    for z, w in nodes:
        s = (2 * j + 1 + z) / (2 * grid)
        h = kernel.h_value(s, small, large)
        result.append((s, pi * s.sqrt(), 16 * pi**10 * w * s**8 * h / (2 * grid)))
    return result


def value(i):
    n = 2 + 2 * theta[i].cos()
    r = n.sqrt()
    total = arb(0)
    for _, x, weight in table:
        z = x * r
        total += weight * (2 * z).bessel_j(8) / z**8
    return total + arb(0, arb("1e-14"))


def parallel(f, count, jobs):
    if jobs == 1:
        return [f(i) for i in range(count)]
    # Fork to share the tables. Serialize the Arb intervals outwards as decimal balls.
    if f is panel:
        with get_context("fork").Pool(jobs) as pool:
            return [
                [tuple(arb(x) for x in t) for t in items]
                for items in pool.map(panel_text, range(count))
            ]
    with get_context("fork").Pool(jobs) as pool:
        return [arb(x) for x in pool.map(value_text, range(count))]


def panel_text(i):
    return [tuple(x.str(42) for x in t) for t in panel(i)]


def value_text(i):
    return value(i).str(36)


def check(strict, jobs):
    global pi, grid, nodes, small, large, table, theta
    ctx.prec = 200 if strict else 156
    pi = kernel.pi = arb.pi()
    k = 188 if strict else 160
    J, T = kernel.prob.coefficients(k)[-2:]
    q = arb("0.044")
    assert (-pi).exp() < q
    for series, bound in ((T, 240), (J, 400)):
        error = 10**12 * (9 * q) ** k / (q**2 * (1 - 9 * q))
        assert sum(abs(v) * q ** (j - 2) for j, v in enumerate(series) if j >= 2) + error < bound

    R = 68 if strict else 64
    gamma = pi * arb(6).sqrt()
    tail = (
        16
        * pi**10
        / factorial(8)
        * 400
        * arb(R) ** 8
        * arb(R).sqrt()
        * (-gamma * arb(R).sqrt()).exp()
        / (gamma - 17 / arb(R).sqrt())
    )
    assert tail < arb("2e-8")
    n = 96 if strict else 88
    interp = 4 * 16 * pi**10 * R**9 / 9 * (pi**2 * R) ** n / (factorial(n) * factorial(n + 8))
    assert interp < arb("1e-12")
    print(
        "Cutoff",
        R,
        "interpolation nodes",
        n,
        "tail",
        tail.str(6),
        "interpolation",
        interp.str(6),
        flush=True,
    )

    small, large = kernel.short(T, 44 if strict else 40), kernel.large(J, T)
    grid = 5 if strict else 4
    nodes = kernel.rule(52 if strict else 48)
    outer = (
        2
        * R
        * (16 * pi**10 / factorial(8))
        * (R + 1) ** 8
        * 5000
        * (2 * pi * arb(2).sqrt()).exp()
        * (arb(1) / 4) ** 96
        * 4
        / 3
    )
    assert outer < arb("1e-14")
    table = [entry for group in parallel(panel, R * grid, jobs) for entry in group]
    print("Frequency nodes", len(table), "outer error", outer.str(6), flush=True)
    theta = [pi * (2 * i + 1) / (2 * n) for i in range(n)]
    data = parallel(value, n, jobs)
    assert all(x > arb("0.00015") for x in data)
    coeff = [
        (1 if j == 0 else 2) * sum(y * (t * j).cos() for t, y in zip(theta, data)) / n
        for j in range(n)
    ]
    bound = sum(j**2 * abs(x) for j, x in enumerate(coeff))
    print("Angular second derivative bound", bound.str(6), flush=True)
    steps = 4096 if strict else 2048

    def eval_poly(i):
        # Clenshaw loses interval accuracy at large degrees. Evaluate as a cosine series.
        return sum(x * (arb(i * j) / steps).cos_pi() for j, x in enumerate(coeff))

    low = min(eval_poly(i).lower() for i in range(steps + 1))
    correction = bound * (pi / steps) ** 2 / 8 + tail + interp
    print("Grid minimum", low.str(9), "allowance", correction.str(7), flush=True)
    assert low - correction > arb("0.00015")
    print("Negative derivative in squared radius exceeds 0.00015 throughout [0,4].")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    p = argparse.ArgumentParser()
    p.add_argument("--jobs", type=int, default=1)
    p.add_argument("--strict", action="store_true")
    args = p.parse_args()
    check(args.strict, args.jobs)
