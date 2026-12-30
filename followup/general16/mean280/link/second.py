"""Independent Fraction check by direct evaluations and forward differences."""

from fractions import Fraction as Q
from functools import lru_cache as memo
from math import comb, factorial, prod, lcm
import json
from pathlib import Path


@memo(None)
def gegen(j, n):
    lam = Q(n - 2, 2)
    return [
        (-1) ** i
        * 2 ** (j - 2 * i)
        * prod(lam + k for k in range(j - i))
        / (factorial(i) * factorial(j - 2 * i) * comb(j + n - 3, j))
        for i in range(1 + j // 2)
    ]


def value(x, n, coeff):
    return sum(
        c * sum(b * x ** (j - 2 * i) for i, b in enumerate(gegen(j, n)))
        for j, c in enumerate(coeff, 1)
    )


def half(A, depth=0):
    if min(A) > 0:
        return 1
    assert min(A[0], A[-1]) > 0 and depth < 70
    left = []
    right = []
    for j in reversed(range(len(A))):
        left.append(A[0] << j)
        right.append(A[-1] << j)
        A = [x + y for x, y in zip(A, A[1:])]
    return half(left, depth + 1) + half(right[::-1], depth + 1)


def check(f, l, h, d):
    vals = [f(l + (h - l) * j / d) for j in range(d + 1)]
    # Newton series in u=(x-l)/(h-l), interpolated at j/d.
    coefficients = [Q(0)] * (d + 1)
    basis = [1]
    for j in range(d + 1):
        for i, v in enumerate(basis):
            coefficients[i] += v * vals[0] / factorial(j)
        basis = [d * s - j * t for s, t in zip([0] + basis, basis + [0])]
        vals = [x - y for x, y in zip(vals[1:], vals)]
    bezier = [
        sum(coefficients[j] * comb(i, j) / comb(d, j) for j in range(i + 1)) for i in range(d + 1)
    ]
    L = lcm(*(x.denominator for x in bezier))
    return half([int(x * L) for x in bezier])


def capden(t, d):
    s = t / (1 + 2 * t)
    a = (1 + s) / (1 + 14 * s) if d == 3 else 1 / (16 * s)
    p0 = (
        (2 * a - s) / 14 - s * a * a
        if d == 3
        else (Q(3, 16) - s + 2 * a * (1 - s) + (1 - 14 * s) * a * a) / 14
    )
    assert p0 > 0
    return (d - 2) * (1 - s) * (1 + a) ** 2 / p0


def verify(data):
    N, h, k, row = data
    assert len(row) == 15 and min(row) >= 0
    b = [Q(c, 10**11) for c in row[:8]]
    g = [Q(c, 10**11) for c in row[8:13]]
    a, eta = [Q(c, 10**11) for c in row[13:]]

    @memo(None)
    def slack(t, upper=0):
        return eta - value(t, 16, b) - upper * (a + value((4 * t - 1) / 3, 15, g))

    v = 1 + sum(g) + (1 - 2 * h) * a
    assert min(slack(Q(1, 2), i) for i in (0, 210)) > v
    cnt = check(slack, Q(-1), Q(1, 2), 8)
    for m in range(1, 16):
        cnt += check(lambda t: slack(t, m), Q(-1, m + 1), Q(-1, m + 2) if m < 15 else Q(0), 8)
    for d, l, r in ((3, Q(0), Q(1, 3)), (4, Q(1, 3), Q(1, 2))):

        def f(t):
            den = 1 + (4 * t - 10 * t * t if d == 3 else 6 * t - 8 * t * t)
            ratio = capden(t, d)
            assert den * ratio == 14 * (d - 2) * (1 + t) * (2 + 19 * t if d == 3 else 1 + 18 * t)
            return slack(t, ratio) * den

        cnt += check(f, l, r, 10)
    assert not eta or N > 0
    ceiling = sum(b) + h * h * a + (N - 1) * eta
    assert ceiling < Q(k)
    print("N", N, "offset", h, "ceiling", ceiling, "slope", eta, "surplus", a, "pieces", cnt)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for d in json.loads(Path(__file__).with_name("rates.json").read_text()):
        verify(d)
