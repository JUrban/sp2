"""Strengthened constants. Only the standard library is needed."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from audit import *


def phi(r):
    return r * (26 - r) / 312


U = {11: 34, 12: 42, 13: 96, 14: 206, 15: 543, 16: 5427}


def bernstein(f, l, r, n):
    a = power(f, l, r, n)
    return [sum(a[k] * Q(comb(i, k), comb(n, k)) for k in range(i + 1)) for i in range(n + 1)]


def test(d):
    if d < 16:
        n = max(3, d - 10)
        f = normalize(lambda t: lower(d, t), d, n)
    else:
        n = 13

        def f(t):
            return sum(Q(x, ROOT[0]) * zonal(16, j, t) for j, x in enumerate(ROOT))

    a = s(d)
    m = Q(1, 2)
    c = a + (1 - a) * phi(Q(1))
    beta = Q(25, 26) * 2 * (a - c * c) / (1 - a * a)
    assert 0 < beta < 1
    assert min(power(f, a, c, n)[1:]) >= 0
    assert f(a) <= 0 and f(1) <= H[d]

    def F(r):
        return f(a + (1 - a) * phi(r)) - f(a)

    A = 2 * F(m)
    if d == 11:
        assert F(Q(1)) < 1 and F(Q(1)) * H[d] < U[d]
        # Bound by the chord from 0 to 1 after the substitution.
        b = bernstein(lambda x: x * F(Q(1)) - F(x), Q(0), Q(1), 2 * n)
        assert min(b) >= 0
        print(d, "T bound", float(F(Q(1)) * H[d]), "PASS")
    else:
        assert A > 0 and A * H[d - 1] < U[d]
        for l, r, k in [(Q(0), m, 0), (m, Q(1), beta)]:
            b = bernstein(lambda x: A * x * (1 + k * (2 * x - 1)) - F(x), l, r, 2 * n)
            assert min(b) >= 0
        print(d, "T bound", float(A * H[d - 1]), "beta", beta, "PASS")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    for d in range(11, 17):
        test(d)
