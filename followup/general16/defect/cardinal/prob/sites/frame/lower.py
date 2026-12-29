"""Lower Gram estimates for the exact reciprocal multipliers. Python 3.10+, python-flint."""

from flint import arb, arb_poly, ctx
from pathlib import Path
import argparse
import sys
import multiprocessing as mp

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent))
import verify as base
from verify import X, laws, laguerre, pack, positive, ray, ratio


def kernel(i):
    pi = arb.pi()
    alpha = ratio(16, 5) if i == 1 else ratio(5, 2)
    raw = (here / "data.txt").read_text().splitlines()[i - 1]
    c = [ratio(int(q), 10**15) for q in raw.split()]
    assert len(c) == 24

    def pairs(coefs):
        p = sum(u * laguerre(j) for j, u in enumerate(coefs))
        q = sum(u * (-1) ** j * laguerre(j) for j, u in enumerate(coefs))
        return p(alpha * X), q((pi * pi / alpha) * X)

    k, K = pairs(c[:12])
    q, Q = pairs(c[12:])
    assert min(u.degree() for u in [k, K, q, Q, k - q]) == 11
    leaves = [ray(-K, arb(4)), ray(Q, arb(4)), ray(k - q, arb(0))]
    diag = (pi / alpha) ** 8 * Q[0]
    assert diag > (ratio(2, 3) if i == 1 else 12)
    print("Index", i, "diagonal", diag.str(12), "ray intervals", *leaves, flush=True)
    return k, alpha


def polynomial(i, pool):
    count = m * Tmax
    groups = [(i, u, min(u + 512, count + 1)) for u in range(0, count + 1, 512)]
    points = [arb(*p) for row in pool.map(base.bin_range, groups) for p in row]
    assert len(points) == count + 1
    w = [b - a for a, b in zip(points, points[1:])]
    if i == 3:
        return arb_poly([arb(0)] + w)
    return arb_poly(w + [1 - points[-1]])


def values(j):
    q = (-ratio(j, m * L)).exp()
    a, b, c, d = polys
    r, t = a(q), b(q)
    h = c(q)
    assert min(r, t, h) > 0
    return [pack(x) for x in (h.log(), -q * d(q) / (m * h), r.log(), t.log())]


def test(i, j, a, b):
    k, alpha = data[i - 1]
    u, v = ratio(j, L), ratio(j + 1, L)
    H, d = a[:2]
    l = 2 * H + alpha * u - a[i + 1]
    r = 2 * (H + d / L) + alpha * v - b[i + 1]
    center = (l + r) / 2
    # Lower bound exp(line) by the tangent at the midpoint.
    lower = center.exp() * (1 + (X - ratio(1, 2)) * (r - l))
    try:
        return positive(lower - k(arb_poly([u, ratio(1, L)])))
    except AssertionError as ex:
        raise ArithmeticError(i, u, ex) from ex


def high(i, last):
    k, alpha = data[i - 1]
    h, d = last[:2]
    # Compare for s=S+x by the lower tangent to log of transform 3, using
    # that the upper transforms 1 and 2 do not increase for nonnegative x.
    r = alpha + 2 * d
    assert r > 0
    f = arb(1)
    terms = [f]
    for j in range(1, 15):
        f = f * r / j
        terms.append(f)
    lower = (alpha * S + 2 * h - last[i + 1]).exp() * arb_poly(terms)
    assert lower.degree() == 14
    return ray(lower - k(S + X), arb(0))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--strict", action="store_true")
    parser.add_argument("--jobs", type=int, default=1)
    cfg = parser.parse_args()
    global m, Tmax, L, polys, data, S
    if cfg.strict:
        ctx.prec = 300
        n, m, Tmax, L, S = 300, 3072, 25, 64, 36
    else:
        ctx.prec = 230
        n, m, Tmax, L, S = 248, 2048, 20, 50, 32
    base.m = m
    print(
        "Precision",
        ctx.prec,
        "bins per unit",
        m,
        "cutoff",
        Tmax,
        "spectral intervals per unit",
        L,
        "ray from",
        S,
        flush=True,
    )
    data = [kernel(i) for i in [1, 2]]
    laws.lo, laws.hi, laws.error = laws.prepare(n)
    laws.shape()
    start = mp.get_context("fork")
    with start.Pool(cfg.jobs) as pool:
        a, b, c = (polynomial(i, pool) for i in [1, 2, 3])
    print("Bin masses", m * Tmax, "per law", flush=True)
    polys = a, b, c, c.derivative()
    with start.Pool(cfg.jobs) as pool:
        rows = [[arb(*a) for a in row] for row in pool.map(values, range(S * L + 1), chunksize=12)]
    for i in (1, 2):
        n = sum(test(i, j, a, b) for j, (a, b) in enumerate(zip(rows, rows[1:])))
        print(
            "Index",
            i,
            "checked",
            S * L,
            "intervals in",
            n,
            "pieces, ray in",
            high(i, rows[-1]),
            flush=True,
        )
    print("PASS")


if __name__ == "__main__":
    main()
