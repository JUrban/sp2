"""Exact bounds at even two-adic reduction n=2 and h=u=1."""

from math import isqrt
from fractions import Fraction as Q
from pathlib import Path
import runpy

half = runpy.run_path(str(Path(__file__).resolve().parents[3] / "half" / "half.py"))
inner = half["inner"]


def root(d):
    # The only required improvements by extending the lattice.
    if d in (288, 392):
        return 2
    return half["root"](d)


def row(k, bound):
    n = 2 * k * k
    best = Q(19)
    for r in range(9):
        R = r + 2
        for g in range(1, 6):
            for t in range(9):
                if half["B"](n, r, g, t) + 1 + Q(t, 2) + R <= best:
                    continue
                F = max(inner(n, r, g, t), Q(2))
                if r:
                    U = min(F + R, max(F + r + Q(9, 16), 8 + r + R))
                else:
                    U = F + 4 / F
                best = max(best, U)
    assert best**2 < n * bound**2
    print(k, best, "<", bound, "times sqrt", n)


def remaining():
    lo = Q(8499, 1000)
    hi = Q(15358, 1000)
    T = Q(15999, 1000)
    mid = Q(23, 2)

    def forbid(x, y, v, c):
        assert min((f - v) * (T - f) for f in (x, y)) > c

    forbid(lo, hi, 0, 6)
    for k, W, c in [(15, Q(27, 4), 4), (17, Q(119, 20), 6)]:
        assert 143**2 < 2 * k * k * W**2
        forbid(lo, hi, W, c)
    assert 143**2 < 2 * 11**2 * 11**2
    forbid(mid, hi, 11, 2)
    forbid(mid, hi, Q(101, 10), Q(28, 9))
    d = Q(449, 100)
    assert T - mid > d
    f = Q(39, 5)
    assert lo - Q(28, 9) / d > f
    # Primes at least five
    A = Q(1415, 1000)
    assert A**2 > 2
    assert A + Q(6, 5) / (f - Q(27, 4)) < d
    # Prime three
    assert f - Q(2) / (d - 2 * A / 3) > 7 > Q(27, 4)
    # Index nine
    assert 143**2 < 2 * 27**2 * 4**2
    assert 8 * A / 3 + Q(6, 9) / (7 - 4) < d
    print("first, second, third layer tests passed")


if __name__ == "__main__":
    assert root(32) > 3 and root(8) > 7
    half["B"].__wrapped__.__globals__["root"] = root
    assert half["B"](18, 0, 2, 0) == 32 and half["B"](98, 0, 1, 0) == 64
    row(1, Q(15358, 1000))
    for k in (3, 5, 7):
        row(k, Q(11))
    row(9, Q(101, 10))
    remaining()
