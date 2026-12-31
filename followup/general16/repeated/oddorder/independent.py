"""Repeat the arithmetic without the price table's mesh or polynomial conversion."""

from fractions import Fraction as R
from functools import lru_cache
from itertools import product
from math import prod
from collections import Counter


@lru_cache(None)
def lower(u):
    # cos(pi*x) for x in [0,1/2], use pi < 355/113.
    v = (R(355, 113) * (u % 1 - R(1, 2))) ** 2
    z = 1
    for i in range(14, 0, -2):
        z = 1 - v * z / (i * (i - 1))
    return max(R(0), z)


def bound(k, x, t):
    def charge(u):
        return min(lower(2 * u) / 2, (t + lower(3 * u)) / 4, t / 3)

    return sum(16 * charge((j + x) / k) for j in range(k)) / k


def quadrature():
    # Bound large orders with just the Lipschitz constant and a finer grid.
    for t, b in ((R(1), R(19, 5)), (R(3, 2), R(19, 4))):
        vals = []
        for k in range(5, 61, 2):
            for x in [R(0), R(1, 3), R(2, 3), R(1, 2)]:
                vals.append((bound(k, x, t), k, x))
        a, k, x = min(vals)
        assert a > b
        print("small orders", t, k, x, int(a * 10**5))
        bulk = bound(96, R(0), t)
        # 16 times mean differs from integral by at most 4*pi/k
        # on nearest-point intervals; the 96-step chord sum is a lower bound.
        assert bulk - 4 * R(355, 113 * 61) > b
        print("large orders", t, int((bulk - 4 * R(355, 113 * 61)) * 10**5))


def intervals():
    # Use the original compression separately on 0.001-wide intervals.
    worst = 1000
    for i in range(12990, 15700):
        a, b = R(i, 1000), R(i + 1, 1000)
        d = 16 - b - R(1, 256)
        s = max(a - R(61, 5), R(3, 2) * a - R(77, 4))
        if a >= 15:
            s = max(s, (a - (16 - a) / (1 - 12 * (16 - a) / a)) / 2)
        v = min(1, 1 / s)
        diag = (d - v) / 2
        cross = d * s * s / b
        worst = min(worst, diag + cross - 1)
        assert diag + cross > 1
    print("minimum excess in compression, units of 1/100000", int(worst * 10**5))


def parity():
    # E8 in the simple root basis, Dynkin tree with arms of 1,2,4.
    edges = [(0, 1), (0, 2), (2, 3), (0, 4), (4, 5), (5, 6), (6, 7)]

    def val(x):
        return (x.bit_count() + sum(1 for i, j in edges if x >> i & x >> j & 1)) % 2

    signs = Counter(sum(val(x) ^ ((x & c).bit_count() % 2) for x in range(256)) for c in range(256))
    assert set(signs) == {120, 136}
    counts = Counter(val(x) for x in range(256))
    assert counts[1] == 120
    print("one factor", counts[1], "odd classes, sign counts", sorted(signs.items()))

    # Sample integer directions against all signed-coordinate roots
    # by multiset of products along rational directions.
    def roots(n):
        for i in range(n):
            for j in range(i):
                for a, b in product([-2, 2], repeat=2):
                    yield tuple(a * (k == i) + b * (k == j) for k in range(n))
        for x in product([-1, 1], repeat=n):
            if prod(x) == 1:
                yield x

    rt = list(roots(8))

    def reps(n, t):
        if not n:
            yield ()
        else:
            for a in range(min(t, n), 0, -1):
                for rest in reps(n - a, a):
                    yield (a,) + rest

    tested = 0
    for n in range(1, 7):
        for v in reps(n, n):
            dots = Counter(sum(a * b for a, b in zip(v, r)) for r in rt)
            norm = sum(a * a for a in v)
            for i, c in enumerate([60, 36, 30], 1):
                assert sum(h * d ** (2 * i) for d, h in dots.items()) == c * (4 * norm) ** i
            tested += 1
    print("moment evaluations", tested)
    assert (R(147, 10)) ** 2 < R(3, 10) ** 2 * 3000
    assert (R(147, 10) * R(3, 4)) ** 2 < R(2, 9) ** 2 * 3000
    assert (R(147, 10) * R(2, 3)) ** 2 < R(18, 100) ** 2 * 3000
    # Quadratic estimate without locating roots, by interval sampling
    for i in range(1250, 4000):
        x = R(i, 10000)
        assert x * (180 - 288 * (x + R(1, 10000)) + 150 * x * x) > 15
    assert R(2, 5) * (180 - R(288 * 288, 600)) > 15
    print("all comparisons passed")


if __name__ == "__main__":
    quadrature()
    intervals()
    parity()
