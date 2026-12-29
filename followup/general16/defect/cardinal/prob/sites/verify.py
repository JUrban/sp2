"""Verify the sampled signed-field estimates. Python 3.10+ and python-flint."""

from flint import arb, arb_poly, ctx
from math import comb, factorial
from pathlib import Path
import argparse
import sys
import multiprocessing as mp

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent))
import check as laws
from check import ratio


X = arb_poly([0, 1])


def positive(p, depth=0):
    """Certify p>0 on [0,1] by Abel summation and bisection."""
    v = arb(0)
    for a in p.coeffs():
        v += a
        if not v > 0:
            assert depth < 24, (p[0], p(arb(1)))
            return sum(positive(p(arb_poly([ratio(j, 2), ratio(1, 2)])), depth + 1) for j in (0, 1))
    assert v > 0
    return 1


def ray(p, x):
    """Certify p>0 on [x,infinity) by two intervals in the variable t-x."""
    f = p(X + x)
    return positive(f) + positive(arb_poly(f.coeffs()[::-1]))


def laguerre(k):
    return arb_poly(
        [ratio((-2) ** j * comb(k + 7, k - j), factorial(j) * comb(k + 7, 7)) for j in range(k + 1)]
    )


def kernel(i):
    pi = arb.pi()
    alpha = ratio(16 if i == 1 else 12, 5)
    line = (here / "data.txt").read_text().splitlines()[i - 1]
    *v, t = [ratio(int(q), 10**13) for q in line.split()]
    assert len(v) == (22 if i == 1 else 10) and t > 0
    p = sum(c * laguerre(j) for j, c in enumerate(v))
    q = sum(c * (-1) ** j * laguerre(j) for j, c in enumerate(v))
    diag = (pi / alpha) ** 8 * q[0] + t * (pi * 6) ** 8 * factorial(7) / factorial(15)
    target = ratio(3, 4) if i == 1 else ratio(25, 2)
    assert 0 < diag < target
    main = -q((pi**2 / alpha) * X)
    assert main.degree() == p.degree() == len(v) - 1
    leaves = ray(main, arb(4))
    # Tail factor T0(s). Its constant term and its derivative coefficients are positive.
    Y = 1 + X * ratio(1, 6)
    T = Y**2 - 32 / (pi**2 * 6) * Y + 16 * 17 / (4 * pi**2 * 36) * X
    assert min(T.coeffs()) > 0
    # For s>=32 compare t*T(0)*(1+s/6)^(-16) with (1+s/a)^(-32).
    S = arb(32)
    a = 5 * (1 + i)
    tail = ray(p(alpha * X), S)
    assert t * T[0] * (1 + S / a) ** 32 > (1 + S / 6) ** 16
    assert 12 + S > a
    print("Index", i, "diagonal", diag.str(12), "ray intervals", leaves, tail, flush=True)
    return p(alpha * X), alpha, t, T


def pack(x):
    # python-flint scalars do not natively pass between worker processes.
    pair = tuple(map(int, x.mid().man_exp())), tuple(map(int, x.rad().man_exp()))
    assert arb(*pair).contains(x)
    return pair


def bin_range(u):
    i, a, b = u
    return [pack(laws.cdf(i, ratio(j, m))) for j in range(a, b)]


def polynomial(i, pool):
    count = m * Tmax
    groups = [(i, u, min(u + 512, count + 1)) for u in range(0, count + 1, 512)]
    points = [arb(*p) for row in pool.map(bin_range, groups) for p in row]
    assert len(points) == count + 1
    w = [b - a for a, b in zip(points, points[1:])]
    if i == 3:
        # Round locations down. Assign [Tmax,infinity) to Tmax.
        return arb_poly(w + [1 - points[-1]])
    # Round up and discard the last tail for a lower transform.
    return arb_poly([arb(0)] + w)


def values(j):
    q = (-ratio(j, m * L)).exp()
    a, b, c, d, e = polys
    r, t = a(q), b(q)
    h = c(q)
    assert min(r, t, h) > 0
    # Upper log at the third measure, lower logs and derivatives for the others.
    return [pack(x) for x in (h.log(), r.log(), -q * d(q) / (m * r), t.log(), -q * e(q) / (m * t))]


def unpack(row):
    x = [arb(*a) for a in row]
    return x[0], [x[1:3], x[3:]]


def test(i, j, a, b):
    # Log convexity gives the secant upper and the tangent lower.
    p, alpha, t, T = data[i - 1]
    u, v = ratio(j, L), ratio(j + 1, L)
    H, z = a
    J, _ = b
    G, m0 = z[i - 1]
    l = 2 * H - G + alpha * u
    r = 2 * J - G - m0 / L + alpha * v
    e, f = l.exp(), r.exp()
    # exp(affine) is bounded by the secant on [0,1].
    target = arb_poly([e, f - e])
    # T is increasing. Use the tangent of the log-convex remaining tail.
    tails = t * (alpha * u).exp() * T(u) / (1 + u / 6) ** 18
    test_poly = (
        p(arb_poly([u, ratio(1, L)])) + tails * (1 + X * ((alpha - 18 / (6 + u)) / L)) - target
    )
    try:
        return positive(test_poly)
    except AssertionError as ex:
        raise ArithmeticError(i, u, ex) from ex


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--strict", action="store_true")
    parser.add_argument("--jobs", type=int, default=1)
    cfg = parser.parse_args()
    global m, Tmax, L, polys, data
    if cfg.strict:
        ctx.prec = 300
        n, m, Tmax, L = 300, 3072, 25, 64
    else:
        ctx.prec = 230
        n, m, Tmax, L = 248, 2048, 20, 50
    print(
        "Precision",
        ctx.prec,
        "bins per unit",
        m,
        "cutoff",
        Tmax,
        "spectral intervals per unit",
        L,
        flush=True,
    )
    data = [kernel(i) for i in [1, 2]]
    laws.lo, laws.hi, laws.error = laws.prepare(n)
    laws.shape()
    start = mp.get_context("fork")
    with start.Pool(cfg.jobs) as pool:
        a, b, c = (polynomial(i, pool) for i in [1, 2, 3])
    print("Bin masses", m * Tmax, "per law", flush=True)
    polys = a, b, c, a.derivative(), b.derivative()
    with start.Pool(cfg.jobs) as pool:
        rows = [unpack(r) for r in pool.map(values, range(32 * L + 1), chunksize=12)]
    for i in (1, 2):
        n = sum(test(i, j, a, b) for j, (a, b) in enumerate(zip(rows, rows[1:])))
        print("Index", i, "checked", 32 * L, "intervals in", n, "pieces", flush=True)
    print("PASS")


if __name__ == "__main__":
    main()
