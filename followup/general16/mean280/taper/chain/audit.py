"""Independent check via harmonic interpolation and Bernstein subdivision."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from polynomials import *
from math import comb, factorial, prod


def solve(rows):
    for i in range(len(rows)):
        pivot = next(k for k in range(i, len(rows)) if rows[k][i])
        rows[i], rows[pivot] = rows[pivot], rows[i]
        rows[i] = [Q(t, rows[i][i]) for t in rows[i]]
        for k, r in enumerate(rows):
            if k != i:
                rows[k] = [p - r[i] * a for p, a in zip(r, rows[i])]
    return [r[-1] for r in rows]


def zonal(d, j, t):
    return sum(
        Q(
            (-1) ** k * factorial(j) * prod(d - 2 + 2 * i for i in range(j - k)),
            2**k * factorial(k) * factorial(j - 2 * k) * prod(d - 2 + i for i in range(j)),
        )
        * t ** (j - 2 * k)
        for k in range(j // 2 + 1)
    )


def power(f, l, r, n):
    x = [Q(i, n) for i in range(n + 1)]
    return solve([[t**j for j in range(n + 1)] + [f(l + (r - l) * t)] for t in x])


def split(b, depth=0):
    if min(b) > 0:
        return 1
    assert b[0] > 0 and b[-1] > 0 and depth < 80
    left, right = [], []
    while b:
        left.append(b[0])
        right.append(b[-1])
        b = [(p + q) / 2 for p, q in zip(b, b[1:])]
    return split(left, depth + 1) + split(right[::-1], depth + 1)


def positive(f, l, r, n):
    a = power(f, l, r, n)
    b = [sum(a[k] * Q(comb(i, k), comb(n, k)) for k in range(i + 1)) for i in range(n + 1)]
    return split(b)


def normalize(f, d, n):
    b = solve([[zonal(d, j, Q(i, n)) for j in range(n + 1)] + [f(Q(i, n))] for i in range(n + 1)])
    assert b[0] > 0 and min(b) >= 0
    assert sum(b) == f(Q(1))
    return lambda x: f(Q(x)) / b[0]


def check(d):
    assert (18 - d) * s(d) == 1 and c(d) - s(d) == (1 - s(d)) * Q(2, 25)
    assert c(d) ** 2 < s(d)
    if d in ncap:
        f = normalize(lambda t: support(d, t), d, d - 9)
        assert f(1) < ncap[d]
        print(d, "support", f(1))
    if d == 16:
        assert len(ROOT) == 14 and min(ROOT) >= 0 and ROOT[0] > 0

        def f(t):
            return sum(Q(x, ROOT[0]) * zonal(16, j, t) for j, x in enumerate(ROOT))

        degree = 13
        print("top pieces", positive(lambda x: -f(x), Q(-1), s(d), degree))
    else:
        degree = max(3, d - 10)
        f = normalize(lambda t: lower(d, t), d, degree)
        assert f(s(d)) == 0
    assert f(1) <= H[d]
    assert min(power(f, s(d), c(d), degree)[2:]) >= 0
    a = 2 * f((s(d) + c(d)) / 2)
    b = f(c(d)) - a
    assert min(a, b) > 0
    m = d - 1
    if d == 11:
        assert f(c(d)) < 1 and f(1) * f(c(d)) < T[d]
        pieces = 0
    else:

        def slack(x):
            return T[d] - (a + b * x) * (H[m] * (1 - x) + T[m] * x)

        k = Q(1)
        if m in ncap:
            k = Q(ncap[m] - H[m], ncap[m] - H[m] + T[m])
            assert 0 < k < 1
        pieces = positive(slack, Q(0), k, 2)
        if k < 1:
            pieces += positive(lambda x: T[d] - (a + b * x) * ncap[m] * (1 - x), k, Q(1), 2)
    print(d, f(1), pieces, "PASS")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    for d in range(11, 17):
        check(d)
